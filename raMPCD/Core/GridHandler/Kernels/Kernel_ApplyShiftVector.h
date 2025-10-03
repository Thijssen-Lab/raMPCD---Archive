#ifndef KERNEL_APPLYSHIFTVECTOR_H
#define KERNEL_APPLYSHIFTVECTOR_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

/*!
    @brief Kernel to apply a fixed shift vector to a slice of particle positions.

    @details Iterates over particle indices `i` over the provided slice. Intended to be used for the Gallilean shift

    @tparam SliceType The type of the slice to apply the shift to. This should be a Cabana AoSoA slice type.
    @param s The slice of particle positions to apply the shift to.
    @param shiftVector The shift vector to apply to the particle positions.
    @param dim The dimensionality of the system.
*/
template <class SliceType>
struct Kernel_ApplyShiftVector {
    Kernel_ApplyShiftVector(SliceType s, scal3 shiftVector, int dim)
        : posSlice(s), dim(dim) {
        for (int d = 0; d < _3D; ++d) {
            this->shift[d] = shiftVector[d];  // copy the shift vector to the member variable
        }
    }

    SliceType posSlice;
    scal3 shift;  // raw pointer is bad but we know that this is a scal3 at most, so use it as such
    const int dim;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int i) const {
        // Apply the shift vector to the particle positions
        for (int d = 0; d < dim; ++d) {
            posSlice(i, d) += shift[d];
        }
    }
};

#endif //KERNEL_APPLYSHIFTVECTOR_H
