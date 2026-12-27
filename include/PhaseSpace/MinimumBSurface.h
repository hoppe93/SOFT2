#ifndef _MINIMUM_B_SURFACE_H
#define _MINIMUM_B_SURFACE_H

#include <softlib/config.h>
#include <softlib/MagneticField/MagneticField2D.h>
#include "SOFTException.h"

/**
 * Represents the curve Z = Z0(R) in the poloidal plane on which
 * the magnetic field strength is stationary along guiding-center
 * orbits, i.e. where
 *
 *    S = B* . grad(B) = 0.
 *
 * If R*Bphi is a flux function, the curve is the same for all
 * momenta. The curve is therefore first computed for p = 0 at every
 * point of the radial grid, and then (cheaply) corrected for the
 * momentum of each particle.
 *
 * The object is not modified after construction, and can be shared
 * between threads. The magnetic field object, on the other hand, can
 * not, and must therefore be passed as an argument.
 */
class MinimumBSurface {
    private:
        unsigned int nr;
        slibreal_t *z0=nullptr, *dz0=nullptr;

        slibreal_t raxis, zaxis;
        slibreal_t rmin, rmax, zmin, zmax;  // Domain bounds
        slibreal_t h;                       // Step length for finite differences
        slibreal_t tolerance;               // Tolerance in Z0

        void Differentiate(
            MagneticField2D*, const slibreal_t, const slibreal_t, const slibreal_t,
            slibreal_t&, slibreal_t&
        ) const;
        bool Solve(
            MagneticField2D*, const slibreal_t, const slibreal_t,
            slibreal_t&, slibreal_t&, slibreal_t&
        ) const;
        void Trace(MagneticField2D*, const slibreal_t*, const int, const slibreal_t);

    public:
        MinimumBSurface(MagneticField2D*, const slibreal_t*, const unsigned int);
        ~MinimumBSurface();

        MinimumBSurface(const MinimumBSurface&) = delete;
        MinimumBSurface& operator=(const MinimumBSurface&) = delete;

        static slibreal_t EvaluateS(
            MagneticField2D*, const slibreal_t, const slibreal_t, const slibreal_t
        );

        void Locate(
            MagneticField2D*, const unsigned int, const slibreal_t, const slibreal_t,
            slibreal_t&, slibreal_t&, slibreal_t&
        ) const;

        slibreal_t GetAxisOffset() const { return this->h; }
        slibreal_t GetZ0(const unsigned int ir) const { return this->z0[ir]; }
        slibreal_t GetDZ0(const unsigned int ir) const { return this->dz0[ir]; }
};

class MinimumBSurfaceException : public SOFTException {
    public:
        template<typename ... Args>
        MinimumBSurfaceException(const std::string &msg, Args&& ... args)
            : SOFTException(msg, std::forward<Args>(args) ...) {
            AddModule("Minimum-B surface");
        }
};

#endif/*_MINIMUM_B_SURFACE_H*/
