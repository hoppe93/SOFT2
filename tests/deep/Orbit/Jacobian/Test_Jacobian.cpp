/**
 * Unit test for the analytical spatial Jacobian, in an up-down
 * asymmetric magnetic field. It is compared to
 *
 * - the expression of Petrov and Harvey [PPCF 58 (2016)], which
 *   requires the poloidal flux, with all radial derivatives taken
 *   along the surface that orbits are launched from, and
 * - the numerical Jacobian, obtained by following two neighbouring
 *   orbits. This is only done without drifts, since the momentum-space
 *   factor of the numerical Jacobian assumes a zero orbit width.
 */

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <softlib/config.h>
#include <softlib/Configuration.h>
#include <softlib/Configuration/ConfigurationScript.h>
#include "Init/InitConfig.h"
#include "Orbit/ParticlePusher.h"
#include "PhaseSpace/ParticleGenerator.h"
#include "../../PhaseSpace/Test_MinimumBSurface.h"

#include "Test_Jacobian.h"

using namespace std;

/**
 * Evaluate the Petrov-Harvey Jacobian (times dtau and drho) in the
 * launch point of the given orbit.
 */
slibreal_t Test_Jacobian::PetrovHarvey(
    MagneticField2D *mf, const bool drifts, Particle *p, Orbit *o
) {
    slibreal_t *X0 = o->GetX();
    const slibreal_t
        p0  = sqrt(o->GetP2()[0]),
        B0  = o->GetBabs()[0],
        xi0 = o->GetPpar()[0] / p0,
        g0  = sqrt(1 + p0*p0),
        q_m = p->GetCharge() / (g0*p->GetMass()),
        u0  = p0*LIGHTSPEED / g0,
        R0  = hypot(X0[0], X0[1]),
        Z0  = X0[2],
        dZ0 = p->GetDZ0(),
        dtau = o->GetTau()[1] - o->GetTau()[0];

    struct flux_diff *fd = mf->EvalFluxDerivatives(X0);
    const slibreal_t dpsi_dR = (fd->dpsi_dR + dZ0*fd->dpsi_dZ) / (2*M_PI);

    if (!drifts)
        return u0/B0 * fabs(dpsi_dR*xi0) * dtau * p->GetDRho();

    struct magnetic_field_data mfd = mf->EvalDerivatives(R0, 0.0, Z0);
    const slibreal_t
        bphi       = mfd.B[1] / B0,
        dB0_dR     = mfd.gradB[0] + dZ0*mfd.gradB[2],
        dBphi_dR   = mfd.J[1][0]  + dZ0*mfd.J[1][2],
        dbphiR0_dR = bphi + R0/B0*dBphi_dR - bphi*R0/B0*dB0_dR,
        T1 = q_m*dpsi_dR*xi0,
        T2 = dbphiR0_dR*u0*xi0*xi0,
        T3 = 0.5*bphi*R0/B0*dB0_dR*u0*(1.0 - xi0*xi0);

    return u0 / (fabs(q_m)*B0) * fabs(T1 - T2 + T3) * dtau * p->GetDRho();
}

/**
 * Compute the Jacobian along a number of orbits.
 *
 * mf:        Magnetic field.
 * drifts:    Include guiding-center drifts.
 * equation:  Equation to solve ("guiding-center" or "particle").
 * numerical: Force numerical evaluation of the Jacobian.
 * perTime:   On return, the Jacobian divided by the time step, in the
 *            first point of each orbit.
 * reference: On return, the Petrov-Harvey Jacobian of each orbit.
 *
 * RETURNS the median value of the Jacobian along each orbit (the
 * numerical Jacobian is noisy in isolated points).
 */
vector<slibreal_t> Test_Jacobian::Jacobians(
    MagneticField2D *mf, const bool drifts, const string& equation,
    const bool numerical, vector<slibreal_t>& perTime,
    vector<slibreal_t>& reference
) {
    struct global_settings globset;
    globset.include_drifts = drifts;
    globset.particle_pusher = "pusher";

    ConfigurationScript c1, c2, c3;
    CONFBLOCK_EQUATION = c3.RegisterBlockType("@Equation");
    ConfigBlock
        pgen = c1.FromString("r=0.04,0.3,6;\np=15,15,1;\nxi=-0.9,0.9,8;\n", "pgen"),
        push = c2.FromString(
            "equation="+equation+";\ntimeunit=poloidal;\ntime=1;\nnt=200;\n"
            "force_numerical_jacobian="+string(numerical?"yes":"no")+";\n", "push"
        ),
        eqn  = c3.FromString(
            "@Equation guiding-center (guiding-center) {\nmethod=rkdp45;\ntolerance=1e-11;\n}\n"
            "@Equation particle (particle) {\nmethod=rkdp45;\ntolerance=1e-7;\n}\n", "eqn"
        );

    ParticleGenerator pg(mf, &pgen, &globset);
    ParticlePusher pp(mf, &globset, &push, &eqn);
    pp.EnableJacobianCalculation();
    Particle *p = pg.AllocateParticle();

    vector<slibreal_t> median;
    perTime.clear();
    reference.clear();
    while (pg.Generate(p, mf)) {
        Orbit *o = pp.Push(p);
        const orbit_class_t cl = o->GetClassification();
        if (cl != ORBIT_CLASS_PASSING && cl != ORBIT_CLASS_TRAPPED)
            continue;

        const slibreal_t *J = o->GetJdtdrho();
        vector<slibreal_t> v(J, J+o->GetNTau());
        nth_element(v.begin(), v.begin()+v.size()/2, v.end());

        perTime.push_back(J[0] / (o->GetTau()[1] - o->GetTau()[0]));
        // (without drifts, trapped orbits are counted by both +xi and -xi)
        const slibreal_t weight = (cl == ORBIT_CLASS_TRAPPED ? p->GetTrappedWeight() : 1);
        reference.push_back(weight * PetrovHarvey(mf, drifts, p, o));
        median.push_back(v[v.size()/2]);
    }

    delete p;
    return median;
}

/**
 * Compare the analytical Jacobian to the Petrov-Harvey expression
 * and to the numerical Jacobian.
 */
bool Test_Jacobian::Compare(MagneticField2D *mf, const bool drifts) {
    vector<slibreal_t> J, Jnum, perTime, ref, unused;
    J = Jacobians(mf, drifts, "guiding-center", false, perTime, ref);
    Jnum = Jacobians(mf, drifts, "guiding-center", true, perTime, unused);

    if (J.empty() || J.size() != Jnum.size()) {
        this->PrintError("Unexpected number of orbits: %zu and %zu.", J.size(), Jnum.size());
        return false;
    }

    for (size_t i = 0; i < J.size(); i++) {
        if (!(fabs(J[i]-ref[i]) <= 1e-5*fabs(ref[i]))) {
            this->PrintError("Jacobians differ for orbit %zu: %.8e (analytical) and %.8e (Petrov-Harvey).", i, J[i], ref[i]);
            return false;
        }
        if (!drifts && !(fabs(J[i]-Jnum[i]) <= 3e-3*fabs(Jnum[i]))) {
            this->PrintError("Jacobians differ for orbit %zu: %.8e (analytical) and %.8e (numerical).", i, J[i], Jnum[i]);
            return false;
        }
    }

    return true;
}

/**
 * Run the unit test.
 */
bool Test_Jacobian::Run(bool) {
    bool success = true;
    Test_MinimumBSurface field("");
    MagneticField2D *mf = (MagneticField2D*)field.GetAsymmetricField();

    if (Compare(mf, false))
        this->PrintOK("Analytical Jacobian is accurate without drifts.");
    else success = false;

    if (Compare(mf, true))
        this->PrintOK("Analytical Jacobian is accurate with drifts.");
    else success = false;

    // Full orbits use the Jacobian of the guiding-center orbit (the
    // time step differs, since they are followed for slightly longer)
    vector<slibreal_t> Jgc, Jp, ref;
    Jacobians(mf, true, "guiding-center", false, Jgc, ref);
    Jacobians(mf, true, "particle", false, Jp, ref);

    bool equal = !Jp.empty();
    for (size_t i = 0; i < Jp.size() && equal; i++) {
        bool found = false;
        for (size_t j = 0; j < Jgc.size() && !found; j++)
            found = (fabs(Jp[i]-Jgc[j]) <= 1e-4*fabs(Jgc[j]));
        equal = found;
    }
    if (equal)
        this->PrintOK("Full orbits use the guiding-center Jacobian.");
    else {
        this->PrintError("Jacobian of full orbits differs from that of guiding-center orbits.");
        success = false;
    }

    delete mf;

    return success;
}
