/**
 * Reverse projection.
 * Based on a model suggested by Ola Embréus and
 * developed by Mathias Hoppe.
 *
 * The emission directions of a guiding-center are
 *
 *   d(w) = cos(thetap) phat + sin(thetap) (cos(w) g1 + sin(w) g2),
 *
 * and the overlapping fraction is the fraction of the angles w for which
 * the ray from the particle along d(w) hits the detector. The rays from
 * the particle which hit the (square) detector form a pyramid, bounded by
 * four planes through the particle. Hence d(w) hits the detector if
 * n.d(w) >= 0 for the inward normals n of all four planes, and each such
 * condition excludes (at most) a single arc of the circle. No projection
 * onto a plane is made, so nothing is singular when the detector
 * straddles the plane perpendicular to phat.
 */

#include <algorithm>
#include <cmath>
#include <softlib/Vector.h>
#include "Tools/Radiation/Models/Cone.h"
#include "Tools/Radiation/Models/Cone/Projection/Reverse.h"
#include "Tools/Radiation/RadiationParticle.h"

using namespace std;
using namespace __Radiation;

/**
 * Computes the fraction of the guiding-center cone
 * that overlaps the detector for the given particle
 * emission state.
 *
 * rp: Object representing the particle's emitting state.
 */
slibreal_t ConeProjectionReverse::ComputeOverlappingFraction(RadiationParticle *rp) {
    Vector<3> &phat = rp->GetPHat(),
        &e1 = detector->GetEHat1(),
        &e2 = detector->GetEHat2();
    Vector<3> g1, g2;
    
    const slibreal_t ppar = rp->GetPpar(), pperp = rp->GetPperp();
    if (ppar == 0) {
        // TODO Implement radiation from stationary GCs
        return 0.0;
    }

    const slibreal_t
        pn = hypot(ppar, pperp),
        cosThetap = fabs(ppar) / pn,
        sinThetap = fabs(pperp) / pn;
    
    // Vector from the particle to the center of the detector
    const slibreal_t rd2 = 0.5 * detector->GetAperture();
    Vector<3> center = detector->GetPosition() - rp->GetPosition();

    // Quick rejection of the (common) case where the cone misses the sphere
    // circumscribing the detector, which subtends the half-angle 'rho'
    const slibreal_t
        L = center.Norm(),
        sinRho = sqrt(2.0) * rd2 / L;
    if (sinRho < 1) {
        const slibreal_t
            cosRho = sqrt(1 - sinRho*sinRho),
            cosAlpha = phat.Dot(center) / L;    // Angle between phat and center

        // alpha > thetap + rho
        if (cosAlpha < cosThetap*cosRho - sinThetap*sinRho)
            return 0.0;
        // alpha < thetap - rho (only possible if thetap > rho)
        if (cosThetap < cosRho && cosAlpha > cosThetap*cosRho + sinThetap*sinRho)
            return 0.0;
    }

    SetupBasisVectors(phat, g1, g2);

    // Vectors from the particle to the corners of the detector
    Vector<3> corner[4] = {
        center + rd2*(e1 + e2),
        center + rd2*(e2 - e1),
        center - rd2*(e1 + e2),
        center + rd2*(e1 - e2)
    };

    /********************************
     * LOCATE THE EXCLUDED ARCS     *
     ********************************/
    slibreal_t start[8], end[8];
    unsigned int narcs = 0;
    for (unsigned int k = 0; k < 4; k++) {
        Vector<3> n = Vector<3>::Cross(corner[k], corner[(k+1)%4]);
        slibreal_t orientation = n.Dot(center);

        // Particle in the plane of the detector
        if (orientation == 0)
            return 0.0;
        else if (orientation < 0)
            n = -1.0*n;

        // The ray hits on this side of the plane if A + B cos(w) + C sin(w) >= 0
        const slibreal_t
            A = cosThetap * n.Dot(phat),
            B = sinThetap * n.Dot(g1),
            C = sinThetap * n.Dot(g2),
            R = hypot(B, C);

        if (A >= R)         // Entire circle is on the inside
            continue;
        else if (A <= -R)   // Entire circle is on the outside
            return 0.0;

        // Excluded arc: |w - w0| < halfWidth
        const slibreal_t
            w0 = atan2(-C, -B),
            halfWidth = acos(A / R);
        slibreal_t w1 = w0 - halfWidth;
        if (w1 < 0)
            w1 += 2.0*M_PI;
        const slibreal_t w2 = w1 + 2.0*halfWidth;

        // Split arcs crossing w = 2*pi
        start[narcs] = w1;
        end[narcs++] = min(w2, static_cast<slibreal_t>(2.0*M_PI));
        if (w2 > 2.0*M_PI) {
            start[narcs] = 0;
            end[narcs++] = w2 - 2.0*M_PI;
        }
    }

    if (narcs == 0)
        return 1.0;

    /**************************************
     * SUM UP THE ANGLES BETWEEN THE ARCS *
     **************************************/
    // Sort arcs by their starting angle
    for (unsigned int i = 1; i < narcs; i++) {
        for (unsigned int j = i; j > 0 && start[j] < start[j-1]; j--) {
            swap(start[j], start[j-1]);
            swap(end[j], end[j-1]);
        }
    }

    // Gaps smaller than this are due to round-off
    const slibreal_t tol = 1e-12;
    slibreal_t covered = 0, included = 0;
    for (unsigned int i = 0; i < narcs; i++) {
        if (start[i] - covered > tol)
            included += start[i] - covered;
        covered = max(covered, end[i]);
    }
    if (2.0*M_PI - covered > tol)
        included += 2.0*M_PI - covered;

    return included / (2.0*M_PI);
}

/**
 * Setup the emission plane basis vectors g1 & g2.
 *
 * phat:   Unit vector in the direction of guiding-center motion.
 * g1, g2: On return, contains the new basis vectors spanning the emission plane.
 */
void ConeProjectionReverse::SetupBasisVectors(Vector<3> &phat, Vector<3> &g1, Vector<3> &g2) {
    if (phat[1] == 0) {
        g1[0] = g1[2] = 0;
        g1[1] = 1;
    } else {
        g1[0] = phat[1];
        g1[1] =-phat[0];

        g1.Normalize();
    }

    g2[0] = phat[1]*g1[2] - phat[2]*g1[1];
    g2[1] = phat[2]*g1[0] - phat[0]*g1[2];
    g2[2] = phat[0]*g1[1] - phat[1]*g1[0];
}

