#ifndef _PROJECTION_EXACT_H
#define _PROJECTION_EXACT_H

#include <softlib/Vector.h>
#include "Tools/Radiation/Models/Cone/Projection/ConeProjection.h"

namespace __Radiation {
    class ConeProjectionExact : public ConeProjection {
        private:
        public:
            ConeProjectionExact(Detector *det) : ConeProjection(det) {}

            virtual slibreal_t ComputeOverlappingFraction(RadiationParticle*);
            void SetupBasisVectors(Vector<3>&, Vector<3>&, Vector<3>&);
    };
}

#endif/*_PROJECTION_EXACT_H*/
