/**
 * Unit test for the launching of orbits from the point of
 * minimum magnetic field strength. The following tests are
 * carried out in an up-down asymmetric magnetic field:
 *
 * - Check that B* . grad(B) = 0 on the calculated curve, and that
 *   the slope of the curve is correct.
 * - Check that no orbit passes through a point with lower magnetic
 *   field strength than the point it was launched from, and that
 *   all orbits close on themselves.
 */

#include <algorithm>
#include <cmath>
#include <string>

#include <softlib/config.h>
#include <softlib/Configuration.h>
#include <softlib/Configuration/ConfigurationScript.h>
#include "Init/InitConfig.h"
#include "Orbit/ParticlePusher.h"
#include "PhaseSpace/MinimumBSurface.h"
#include "PhaseSpace/ParticleGenerator.h"

#include "Test_MinimumBSurface.h"

using namespace std;

/**
 * Construct a magnetic field from the flux function
 *
 *   psi = C/2 * (x^2 + (Z/k)^2 + d*Z^3 + e*x*Z),   x = R-Ra
 *
 * and a constant R*Bphi.
 */
MagneticFieldNumeric2D *Test_MinimumBSurface::GetAsymmetricField() {
    const unsigned int NR = 120, NZ = 160, NWALL = 100;
    const slibreal_t Ra = 1.7, F = 3.4, C = 1.2, k = 1.5, d = 0.3, e = 0.3, a = 0.45;

    // (these are later deleted by the magnetic field object)
    slibreal_t
        *R     = new slibreal_t[NR],
        *Z     = new slibreal_t[NZ],
        *Br    = new slibreal_t[NR*NZ],
        *Bphi  = new slibreal_t[NR*NZ],
        *Bz    = new slibreal_t[NR*NZ],
        *Psi   = new slibreal_t[NR*NZ],
        *rwall = new slibreal_t[NWALL],
        *zwall = new slibreal_t[NWALL];

    for (unsigned int i = 0; i < NR; i++)
        R[i] = Ra - 0.55 + 1.1*i/(NR-1.0);
    for (unsigned int j = 0; j < NZ; j++)
        Z[j] = -0.8 + 1.6*j/(NZ-1.0);

    for (unsigned int j = 0; j < NZ; j++) {
        for (unsigned int i = 0; i < NR; i++) {
            const slibreal_t x = R[i]-Ra, z = Z[j];

            Br[j*NR+i]   = -0.5*C*(2*z/(k*k) + 3*d*z*z + e*x) / R[i];
            Bz[j*NR+i]   =  0.5*C*(2*x + e*z) / R[i];
            Bphi[j*NR+i] = F / R[i];
            // (SOFT expects dPsi/dR = -2*pi*R*Bz)
            Psi[j*NR+i]  = -M_PI*C*(x*x + z*z/(k*k) + d*z*z*z + e*x*z);
        }
    }

    for (unsigned int i = 0; i < NWALL; i++) {
        rwall[i] = Ra + a*cos(2*M_PI*i/(NWALL-1.0));
        zwall[i] = k*a*sin(2*M_PI*i/(NWALL-1.0));
    }

    return new MagneticFieldNumeric2D(
        "Asymmetric", "Up-down asymmetric magnetic field",
        R, Z, NR, NZ, Br, Bphi, Bz, Psi,
        Ra, 0.0, nullptr, nullptr, 0, rwall, zwall, NWALL
    );
}

/**
 * Check that S = 0 on the curve, and that the slope is correct.
 */
bool Test_MinimumBSurface::CheckCurve(MagneticField2D *mf) {
    const unsigned int N = 41;
    const slibreal_t ra = mf->GetMagneticAxisR(), dr = 1e-4;
    slibreal_t r[3*N], zmax = 0;

    for (unsigned int i = 0; i < N; i++) {
        r[3*i+1] = ra - 0.35 + 0.7*i/(N-1.0) + 0.004;
        r[3*i]   = r[3*i+1] - dr;
        r[3*i+2] = r[3*i+1] + dr;
    }

    MinimumBSurface s(mf, r, 3*N);
    for (unsigned int i = 0; i < N; i++) {
        const unsigned int j = 3*i+1;
        const slibreal_t
            z = s.GetZ0(j),
            S = MinimumBSurface::EvaluateS(mf, r[j], z, 0),
            Sref = MinimumBSurface::EvaluateS(mf, r[j], z+0.01, 0),
            slope = (s.GetZ0(j+1)-s.GetZ0(j-1)) / (2*dr);

        if (!(fabs(S) < 1e-6*fabs(Sref))) {
            this->PrintError("B* . grad(B) is not zero at R = %.4f. S = %e (compared to %e).", r[j], S, Sref);
            return false;
        }
        if (!(fabs(slope - s.GetDZ0(j)) < 1e-4)) {
            this->PrintError("Wrong slope of minimum-B curve at R = %.4f: %e (expected %e).", r[j], s.GetDZ0(j), slope);
            return false;
        }

        zmax = max(zmax, (slibreal_t)fabs(z));
    }

    // Make sure that the test is not trivial
    if (zmax < 1e-3) {
        this->PrintError("The minimum-B curve coincides with the midplane.");
        return false;
    }

    return true;
}

/**
 * Generate orbits and check that the magnetic field strength is
 * never lower than in the first point of the orbit.
 */
bool Test_MinimumBSurface::CheckOrbits(MagneticField2D *mf, const bool drifts) {
    unsigned int npassing = 0, ntrapped = 0, ndiscarded = 0;
    struct global_settings globset;
    globset.include_drifts = drifts;
    globset.particle_pusher = "pusher";

    ConfigurationScript c1, c2, c3;
    CONFBLOCK_EQUATION = c3.RegisterBlockType("@Equation");
    ConfigBlock
        pgen = c1.FromString("r=0.02,0.3,8;\np=15,15,1;\nxi=-0.95,0.95,20;\n", "pgen"),
        push = c2.FromString("equation=guiding-center;\ntimeunit=poloidal;\ntime=1;\nnt=500;\n", "push"),
        eqn  = c3.FromString("@Equation guiding-center (guiding-center) {\nmethod=rkdp45;\ntolerance=1e-9;\n}", "eqn");

    ParticleGenerator pg(mf, &pgen, &globset);
    ParticlePusher pp(mf, &globset, &push, &eqn);
    Particle *p = pg.AllocateParticle();

    while (pg.Generate(p, mf)) {
        Orbit *o = pp.Push(p);
        const orbit_class_t cl = o->GetClassification();

        if (cl == ORBIT_CLASS_DISCARDED)
            ndiscarded++;
        if (cl == ORBIT_CLASS_PASSING)
            npassing++;
        else if (cl == ORBIT_CLASS_TRAPPED)
            ntrapped++;
        else
            continue;

        const unsigned int nt = o->GetNTau();
        const slibreal_t *B = o->GetBabs(), *x = o->GetX();
        const slibreal_t Bmin = *min_element(B, B+nt);

        if (Bmin < B[0]*(1-1e-7)) {
            this->PrintError("Orbit not launched from minimum of B: r = %.4f, xi = %.3f, B0 = %.8f, Bmin = %.8f.", p->GetRho(), p->GetXi(), B[0], Bmin);
            return false;
        }

        const slibreal_t
            dR = hypot(x[3*nt-3], x[3*nt-2]) - hypot(x[0], x[1]),
            dZ = x[3*nt-1] - x[2];
        if (hypot(dR, dZ) > 1e-5) {
            this->PrintError("Orbit does not close on itself: r = %.4f, xi = %.3f, distance = %e.", p->GetRho(), p->GetXi(), hypot(dR, dZ));
            return false;
        }
    }

    delete p;

    // Second minima only differ from the first when drifts are included
    if (npassing == 0 || ntrapped == 0 || (ndiscarded > 0) != drifts) {
        this->PrintError("Unexpected orbits: %u passing, %u trapped, %u discarded.", npassing, ntrapped, ndiscarded);
        return false;
    }

    return true;
}

/**
 * Run the unit test.
 */
bool Test_MinimumBSurface::Run(bool) {
    bool success = true;
    MagneticFieldNumeric2D *mf = GetAsymmetricField();

    if (CheckCurve(mf))
        this->PrintOK("Minimum-B curve calculated accurately.");
    else success = false;

    if (CheckOrbits(mf, false))
        this->PrintOK("Orbits launched from minimum of B without drifts.");
    else success = false;

    if (CheckOrbits(mf, true))
        this->PrintOK("Orbits launched from minimum of B with drifts.");
    else success = false;

    delete mf;

    return success;
}
