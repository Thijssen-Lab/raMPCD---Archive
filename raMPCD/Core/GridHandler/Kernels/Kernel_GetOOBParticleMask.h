#ifndef KERNEL_GETOOBPARTICLEMASK_H
#define KERNEL_GETOOBPARTICLEMASK_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/types.h"

/*!
    @brief Kernel to compute the out-of-bounds (OOB) mask for particles

    @details Iterates over particle indices `i` over the provided slice, "returning" a mask of booleans that indicates
    whether each particle is out of bounds of the Cabana grid.

    @tparam SliceType The type of the slice to apply the shift to. This should be a Cabana AoSoA slice type.
    @param slice The slice of particle positions to apply the shift to.
    @param outOfBoundsMask The output mask view that will be filled with true/false values indicating whether each particle is OOB.
    @param gridLowerBound The lower bounds of the grid in each dimension.
    @param gridUpperBound The upper bounds of the grid in each dimension.
    @param dim The dimensionality of the system (2D or 3D).
*/
template <class SliceType>
struct Kernel_GetOOBParticleMask {
    Kernel_GetOOBParticleMask(SliceType slice, dBoolView outOfBoundsMask,
                              const scal3 gridLowerBound, const scal3 gridUpperBound, int dim)
        : posSlice(slice), outOfBoundsMask(outOfBoundsMask), dim(dim) {
        for (int d = 0; d < _3D; ++d) {
            this->gridLowerBound[d] = gridLowerBound[d];
            this->gridUpperBound[d] = gridUpperBound[d];
        }
    }

    SliceType posSlice;
    dBoolView outOfBoundsMask;
    scal3 gridLowerBound;
    scal3 gridUpperBound;
    const int dim;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int i) const {
        // Check if the particle is out of bounds
        bool oob = false;
        for (int d = 0; d < dim; ++d) {
            oob = oob || (posSlice(i, d) < gridLowerBound[d] || posSlice(i, d) > gridUpperBound[d]);
            #ifdef DEBUG_BUILD
            if (Kokkos::isnan(posSlice(i, d))) {
                printf("Particle %d is NaN in dimension %d: %f\n", i, d, posSlice(i, d));
                oob = true;
            }
            #endif
        }
        outOfBoundsMask(i) = oob;  // mark this particle as OOB in the mask as appropriate
    }
};

#endif //KERNEL_GETOOBPARTICLEMASK_H
