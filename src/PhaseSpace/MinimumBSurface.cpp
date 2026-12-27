/**
 * Calculation of the points in which the magnetic field strength
 * is stationary along guiding-center orbits.
 *
 * Along a guiding-center orbit, the magnetic field strength varies as
 *
 *    dB/dt ~ ppar * S,    S = B* . grad(B)
 *                           = [ B + ppar/(q*B) * curl(B) ] . grad(B)
 *
 * (the grad-B and curvature drifts do not contribute to S, since
 * they are both perpendicular to grad(B), except for the part of the
 * latter which is due to the plasma current). The points S = 0 form a
 * curve Z = Z0(R) which passes through the magnetic axis. We locate it
 * by starting on the axis and following the curve, in small steps in R.
 */

#include <algorithm>
#include <cmath>

#include <softlib/config.h>
#include <softlib/MagneticField/MagneticField2D.h>

#include "PhaseSpace/MinimumBSurface.h"

using namespace std;

/**
 * Constructor.
 *
 * mf: Magnetic field.
 * r:  Radial grid on which to evaluate Z0 (in ascending order).
 * nr: Number of radial grid points.
 */
MinimumBSurface::MinimumBSurface(
    MagneticField2D *mf, const slibreal_t *r, const unsigned int nr
) {
    this->nr    = nr;
    this->z0    = new slibreal_t[nr];
    this->dz0   = new slibreal_t[nr];
    this->raxis = mf->GetMagneticAxisR();
    this->zaxis = mf->GetMagneticAxisZ();

    // Optimal step length for a central difference
    this->h         = cbrt(REAL_EPSILON) * this->raxis;
    this->tolerance = 1e4*REAL_EPSILON * this->raxis;

    mf->GetDomainBounds(this->rmin, this->rmax, this->zmin, this->zmax);

    // Maximum step to take in R when following the curve
    const slibreal_t dR = 0.02 * (mf->GetMaxRadius() - this->raxis);

    Trace(mf, r, +1, dR);
    Trace(mf, r, -1, dR);
}

/**
 * Destructor.
 */
MinimumBSurface::~MinimumBSurface() {
    delete [] this->dz0;
    delete [] this->z0;
}

/**
 * Evaluate the function S = B* . grad(B) (which is zero where the
 * magnetic field strength is stationary along the orbit).
 *
 * a: Normalized parallel momentum, m*c*ppar/q (= 0 without drifts).
 */
slibreal_t MinimumBSurface::EvaluateS(
    MagneticField2D *mf, const slibreal_t R, const slibreal_t Z,
    const slibreal_t a
) {
    struct magnetic_field_data &mfd = mf->EvalDerivatives(R, 0.0, Z);
    slibreal_t S = 0;

    for (int i = 0; i < 3; i++)
        S += (mfd.B[i] + a/mfd.Babs * mfd.curlB[i]) * mfd.gradB[i];

    return S;
}

/**
 * Evaluate the derivatives of S with respect to R and Z.
 * The points are kept inside the domain, since the magnetic
 * field may not be defined outside of it.
 */
void MinimumBSurface::Differentiate(
    MagneticField2D *mf, const slibreal_t R, const slibreal_t Z,
    const slibreal_t a, slibreal_t &dSdR, slibreal_t &dSdZ
) const {
    const slibreal_t
        R1 = max(R-h, rmin), R2 = min(R+h, rmax),
        Z1 = max(Z-h, zmin), Z2 = min(Z+h, zmax);

    dSdR = (EvaluateS(mf, R2, Z, a) - EvaluateS(mf, R1, Z, a)) / (R2-R1);
    dSdZ = (EvaluateS(mf, R, Z2, a) - EvaluateS(mf, R, Z1, a)) / (Z2-Z1);
}

/**
 * Solve S(R,Z) = 0 for Z, at fixed R, using Newton's method.
 *
 * R:    Major radius in which to solve for Z.
 * a:    See 'EvaluateS()'.
 * Z:    On entry, initial guess. On return, the solution.
 * dZdR: On return, slope of the curve S = 0.
 * dSdZ: On return, derivative of S with respect to Z.
 *
 * RETURNS true if the iteration converged.
 */
bool MinimumBSurface::Solve(
    MagneticField2D *mf, const slibreal_t R, const slibreal_t a,
    slibreal_t &Z, slibreal_t &dZdR, slibreal_t &dSdZ
) const {
    const int MAXITER = 50;
    slibreal_t dSdR, dZ;

    for (int i = 0; i < MAXITER; i++) {
        Differentiate(mf, R, Z, a, dSdR, dSdZ);
        if (dSdZ == 0)
            return false;

        dZ = -EvaluateS(mf, R, Z, a) / dSdZ;
        Z += dZ;

        if (!(Z > zmin && Z < zmax))
            return false;

        if (fabs(dZ) < this->tolerance) {
            Differentiate(mf, R, Z, a, dSdR, dSdZ);
            dZdR = -dSdR / dSdZ;
            return (dSdZ != 0);
        }
    }

    return false;
}

/**
 * Follow the curve S = 0 from the magnetic axis, and store Z0 and
 * its derivative for all grid points on one side of the axis.
 *
 * r:   Radial grid.
 * dir: +1 to go outwards, -1 to go inwards from the magnetic axis.
 * dR:  Maximum step length in R.
 */
void MinimumBSurface::Trace(
    MagneticField2D *mf, const slibreal_t *r, const int dir, const slibreal_t dR
) {
    // S also vanishes along with the poloidal field on the axis itself,
    // so we must start slightly to the side of it.
    const slibreal_t delta = 1e-2*dR;
    const slibreal_t rlim = (dir > 0 ? mf->GetMaxRadius() : mf->GetMinRadius());
    slibreal_t R = this->raxis + dir*delta, Z = this->zaxis, dZdR = 0, dSdZ = 0;

    // Anything to do on this side of the axis?
    if (dir > 0 ? (r[nr-1] < raxis) : (r[0] >= raxis))
        return;

    if (!Solve(mf, R, 0, Z, dZdR, dSdZ))
        throw MinimumBSurfaceException("Unable to locate the minimum-B surface near the magnetic axis.");

    const slibreal_t sgn = (dSdZ > 0 ? 1 : -1);

    for (unsigned int j = 0; j < nr; j++) {
        const unsigned int i = (dir > 0 ? j : nr-1-j);

        if (dir > 0 ? (r[i] < raxis) : (r[i] >= raxis))
            continue;

        // Close to the axis, where the curve is straight.
        if (fabs(r[i]-raxis) <= delta) {
            z0[i]  = zaxis + dZdR*(r[i]-raxis);
            dz0[i] = dZdR;
            continue;
        }

        while (R != r[i] && dir*(rlim-R) > 0) {
            slibreal_t Rnew = r[i];
            if (fabs(Rnew-R) > dR)
                Rnew = R + dir*dR;
            if (dir*(Rnew-rlim) > 0)
                Rnew = rlim;

            slibreal_t Znew = Z + dZdR*(Rnew-R);
            const slibreal_t Zguess = Znew;

            // If S_Z changes sign, or if we suddenly end up far from the
            // initial guess, the curve is no longer a function of R.
            if (!Solve(mf, Rnew, 0, Znew, dZdR, dSdZ) || dSdZ*sgn <= 0 || fabs(Znew-Zguess) > dR)
                throw MinimumBSurfaceException(
                    "The minimum-B surface is not a unique function of major radius at R = %.6f m. "
                    "Orbits can only be launched for radii between this point and the magnetic axis.",
                    (double)Rnew
                );

            R = Rnew;
            Z = Znew;
        }

        // (extrapolate linearly to points outside the plasma)
        z0[i]  = Z + dZdR*(r[i]-R);
        dz0[i] = dZdR;
    }
}

/**
 * Determine the launch point for a particle with the given
 * momentum, using the pre-calculated curve as an initial guess. If
 * R*Bphi is a flux function, the correction vanishes.
 *
 * mf:   Magnetic field (belonging to the calling thread).
 * ir:   Index of radial grid point.
 * R:    Major radius of radial grid point.
 * a:    Normalized parallel momentum, m*c*ppar/q (= 0 without drifts).
 * Z:    On return, vertical position of the launch point.
 * dZdR: On return, slope of the curve S = 0 in the launch point.
 * dSdZ: On return, Z derivative of S in the launch point.
 */
void MinimumBSurface::Locate(
    MagneticField2D *mf, const unsigned int ir, const slibreal_t R,
    const slibreal_t a, slibreal_t &Z, slibreal_t &dZdR, slibreal_t &dSdZ
) const {
    slibreal_t dSdR;

    Z    = this->z0[ir];
    dZdR = this->dz0[ir];

    // Outside the plasma the curve is only extrapolated.
    if (R <= rmin || R >= rmax) {
        dSdZ = 0;
        return;
    }

    // On the axis, S = 0 does not define Z uniquely
    if (a != 0 && fabs(R-raxis) > 1e2*h) {
        slibreal_t Z1 = Z, dZdR1;
        if (Solve(mf, R, a, Z1, dZdR1, dSdZ)) {
            Z    = Z1;
            dZdR = dZdR1;
            return;
        }
    }

    Differentiate(mf, R, Z, a, dSdR, dSdZ);
}
