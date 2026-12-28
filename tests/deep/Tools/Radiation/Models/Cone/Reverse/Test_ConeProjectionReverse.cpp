/**
 * Specific test of reverse cone model.
 *
 * The overlapping fraction is compared to a brute-force evaluation, in which
 * the emission cone is sampled with rays. The cases include those where the
 * detector straddles the plane perpendicular to the direction of motion
 * (e.g. guiding-centers at a bounce point).
 */

#include <cmath>
#include <softlib/Vector.h>
#include "Tools/Radiation/Detector.h"
#include "Tools/Radiation/Models/Cone/Projection/Reverse.h"
#include "Test_ConeProjectionReverse.h"

using namespace __Radiation;

/**
 * Fraction of the rays on the emission cone which hit the detector.
 */
static slibreal_t BruteForceFraction(
    Detector *det, Vector<3> &X, Vector<3> &phat,
    const slibreal_t cosThetap, const slibreal_t sinThetap
) {
    const unsigned int N = 2000000;
    Vector<3> &e1 = det->GetEHat1(), &e2 = det->GetEHat2(), g1, g2, n;
    Vector<3> D = det->GetPosition() - X;
    const slibreal_t rd2 = 0.5 * det->GetAperture();

    g1[0] = phat[1];
    g1[1] =-phat[0];
    g1[2] = 0;
    g1.Normalize();
    Vector<3>::Cross(phat, g1, g2);
    Vector<3>::Cross(e1, e2, n);

    unsigned int hits = 0;
    for (unsigned int i = 0; i < N; i++) {
        slibreal_t w = 2.0*M_PI*(i+0.5) / N;
        Vector<3> d = cosThetap*phat + sinThetap*(cos(w)*g1 + sin(w)*g2);
        slibreal_t l = D.Dot(n) / d.Dot(n);
        if (l <= 0)
            continue;

        Vector<3> h = l*d - D;
        if (fabs(h.Dot(e1)) <= rd2 && fabs(h.Dot(e2)) <= rd2)
            hits++;
    }

    return static_cast<slibreal_t>(hits) / N;
}

/**
 * Run the test.
 */
bool Test_ConeProjectionReverse::Run(bool) {
    bool success = true;
    slibreal_t _nhat[3] = {-1.0, 0.0, 0.0},
               _Rd[3]   = {1.0, 0.0, 0.0},
               m = 9.109e-31,
               q = 1.602e-19,
               BB[3] = {1.0,0.0,0.0};
    Vector<3> nhat(_nhat), Rd(_Rd);

    // Position of particle and direction of motion (almost perpendicular
    // to the line-of-sight), and cosine of the pitch angle
    const slibreal_t cases[][7] = {
        // x,       y,      z,      px,     py,  pz,    cosThetap
        {0.6334,  0.0030, -0.0158,  0.000,  1.0, 0.150, 1e-4},
        {0.6334,  0.0030, -0.0158,  0.000,  1.0, 0.150, 4e-3},
        {0.6334, -0.0040,  0.0158,  0.000,  1.0, 0.150, 5e-3},
        {0.6334,  0.0030, -0.0158,  0.000, -1.0, 0.150, 1e-2},
        {0.6334,  0.0030, -0.0158,  0.000,  1.0, 0.150, 0.36},
        {0.6450,  0.0015,  0.0004,  0.009,  1.0, 0.000, 0.19},
        // Ordinary case, with the detector in front of the particle
        {0.6000,  0.1455,  0.0000,  0.000,  1.0, 0.000, 0.34}
    };

    Detector *det = new Detector(0.006, 0.0, 1.0, nhat, Rd, 0);
    ConeProjectionReverse *cp = new ConeProjectionReverse(det);

    for (unsigned int i = 0; i < sizeof(cases)/sizeof(cases[0]); i++) {
        Vector<3> X(cases[i]), phat(cases[i]+3);
        phat.Normalize();

        const slibreal_t
            cosThetap = cases[i][6],
            sinThetap = sqrt(1 - cosThetap*cosThetap),
            p = 10.0,
            ppar = p*cosThetap,
            pperp = p*sinThetap,
            gamma = sqrt(1 + p*p);

        RadiationParticle *rp = new RadiationParticle(
            X, phat, 1.0, ppar, pperp, gamma, p*p, Rd, 1.0, BB, BB, m, q, 0, 0, 0
        );

        slibreal_t
            fraction = cp->ComputeOverlappingFraction(rp),
            exact = BruteForceFraction(det, X, phat, cosThetap, sinThetap);

        delete rp;

        if (fabs(fraction - exact) > 2e-6) {
            this->PrintError("Case %u: fraction = %.8e, brute force = %.8e.", i, fraction, exact);
            success = false;
        }
    }

    delete cp;
    delete det;

    return success;
}
