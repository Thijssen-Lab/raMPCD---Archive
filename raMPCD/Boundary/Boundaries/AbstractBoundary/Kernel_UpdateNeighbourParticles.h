#ifndef KERNEL_UPDATENEIGHBOURPARTICLES_H
#define KERNEL_UPDATENEIGHBOURPARTICLES_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/types.h"

/*!
    @brief A kernel to update the neighbour particle mask based on the neighbour cell mask.

    @details Checks the cell of each particle, and if that cell is marked as a neighbour cell then mark the
    corresponding particle as a neighbour too. Iterates over particles to minimise warp divergence.
*/
template <class TCellSlice>
struct Kernel_UpdateNeighbourParticles {
    Kernel_UpdateNeighbourParticles(
        TCellSlice pCell_,
        dBoolView neighbourParticleMask_,
        dBoolView neighbourCellMask_
    ) : pCell(pCell_), neighbourParticleMask(neighbourParticleMask_), neighbourCellMask(neighbourCellMask_) {}

    // state
    TCellSlice pCell;
    dBoolView neighbourParticleMask;
    dBoolView neighbourCellMask;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int pIdx) const {
        int cIdx = pCell(pIdx);
        neighbourParticleMask(pIdx) = neighbourCellMask(cIdx);
    }
};

#endif //KERNEL_UPDATENEIGHBOURPARTICLES_H
