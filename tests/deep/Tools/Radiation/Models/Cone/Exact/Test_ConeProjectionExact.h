#ifndef _TEST_CONEPROJECTION_EXACT_H
#define _TEST_CONEPROJECTION_EXACT_H

#include <string>
#include <softlib/config.h>
#include "Tools/Radiation/Detector.h"
#include "Tools/Radiation/RadiationParticle.h"
#include "Tools/Radiation/Models/Cone/Projection/Exact.h"
#include "../../../../../UnitTest.h"

class Test_ConeProjectionExact : public UnitTest {
    private:
	public:
		Test_ConeProjectionExact(const string& msg) : UnitTest(msg) {}

		bool Run(bool);
};

#endif/*_TEST_CONEPROJECTION_EXACT_H*/
