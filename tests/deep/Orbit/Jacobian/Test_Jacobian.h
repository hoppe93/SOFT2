#ifndef _TEST_JACOBIAN_H
#define _TEST_JACOBIAN_H

#include <string>
#include <vector>
#include <softlib/config.h>
#include <softlib/MagneticField/MagneticField2D.h>
#include "Orbit/Orbit.h"
#include "PhaseSpace/Particle.h"
#include "../../UnitTest.h"

class Test_Jacobian : public UnitTest {
    private:
        std::vector<slibreal_t> Jacobians(
            MagneticField2D*, const bool, const std::string&, const bool,
            std::vector<slibreal_t>&, std::vector<slibreal_t>&
        );
        slibreal_t PetrovHarvey(MagneticField2D*, const bool, Particle*, Orbit*);
    public:
        Test_Jacobian(const std::string& msg) : UnitTest(msg) {}

        bool Compare(MagneticField2D*, const bool);
        bool Run(bool);
};

#endif/*_TEST_JACOBIAN_H*/
