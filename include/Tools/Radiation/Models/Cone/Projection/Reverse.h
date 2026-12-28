#ifndef _PROJECTION_REVERSE_H
#define _PROJECTION_REVERSE_H

#include <softlib/Vector.h>
#include "Tools/Radiation/Models/Cone/Projection/ConeProjection.h"

namespace __Radiation {
    class ConeProjectionReverse : public ConeProjection {
        private:
        public:
            ConeProjectionReverse(Detector *det) : ConeProjection(det) {}

            virtual slibreal_t ComputeOverlappingFraction(RadiationParticle*);
            void SetupBasisVectors(Vector<3>&, Vector<3>&, Vector<3>&);
    };
}

#endif/*_PROJECTION_REVERSE_H*/
