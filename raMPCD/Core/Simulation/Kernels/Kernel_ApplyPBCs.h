#ifndef KERNEL_APPLYPBCS_H
#define KERNEL_APPLYPBCS_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/types.h"
#include "Math/calc.h"

template <class TPosSlice>
struct Kernel_ApplyPBCs {
    Kernel_ApplyPBCs(TPosSlice posSlice, size_t dim, size_t domainSize[3])
        : posSlice(posSlice), dim(dim) {
        for (size_t d = 0; d < _3D; ++d) {
            this->domainSize[d] = domainSize[d];  // copy the domain size for PBCs
        }
    }

    // Simulation state data
    TPosSlice posSlice;  ///< Slice of particle positions

    // metadata vars
    const size_t dim;
    size_t domainSize[3];

    KOKKOS_INLINE_FUNCTION
    void operator()(const int pIdx) const {
        // Apply PBCs
        for (size_t d = 0; d < dim; ++d) {
            posSlice(pIdx, d) = Math::Calc::wrap(posSlice(pIdx, d), domainSize[d]);
        }
    }
};

#endif //KERNEL_APPLYPBCS_H
