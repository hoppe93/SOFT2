#ifndef _TEST_MINIMUM_B_SURFACE_H
#define _TEST_MINIMUM_B_SURFACE_H

#include <string>
#include <softlib/config.h>
#include <softlib/MagneticField/MagneticFieldNumeric2D.h>
#include "../UnitTest.h"

class Test_MinimumBSurface : public UnitTest {
    public:
        Test_MinimumBSurface(const std::string& msg) : UnitTest(msg) {}

        MagneticFieldNumeric2D *GetAsymmetricField();
        bool CheckCurve(MagneticField2D*);
        bool CheckOrbits(MagneticField2D*, const bool);
        bool Run(bool);
};

#endif/*_TEST_MINIMUM_B_SURFACE_H*/
