#ifndef KERNEL_CONSTRUCTNEIGHBOURCELLS_H
#define KERNEL_CONSTRUCTNEIGHBOURCELLS_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/LoopMask/LoopMask.h"
#include "Utils/types.h"

/*!
    @brief Kernel used to take a list of cell corners that are known to be colliding with a boundary, and use that to
    construct a boolean mask representing which cells are neighbouring the boundary.
*/
template <class TCornerNeighCount, class TCornerNeighList>
struct Kernel_ConstructNeighbourCells {
    Kernel_ConstructNeighbourCells(TCornerNeighCount cornerNeighCount, TCornerNeighList cornerNeighList,
                                   LoopMask loopMask, dBoolView neighbourCellMask) :
        cornerNeighCount(cornerNeighCount), cornerNeighList(cornerNeighList), loopMask(loopMask),
        neighbourCellMask(neighbourCellMask) {}

    TCornerNeighCount cornerNeighCount;  // slice of neighbout counts corresponding to each corner
    TCornerNeighList cornerNeighList;  // slice of neighbour cell cardinal indices corresponding to each corner
    LoopMask loopMask;  // loop mask, corresponding to which corners to process
    dBoolView neighbourCellMask;  // output mask of neighbour cells to set

    KOKKOS_INLINE_FUNCTION
    void operator()(const int i) const {
        int globalIdx = loopMask.getGlobalID(i);  // get the global index of the corner particle to process

        for (int n = 0; n < cornerNeighCount(globalIdx); ++n) {
            int cellIdx = cornerNeighList(globalIdx, n);  // get the cardinal index of the neighbour cell
            neighbourCellMask(cellIdx) = true;  // mark this cell as a neighbour cell
        }
    }
};

#endif //KERNEL_CONSTRUCTNEIGHBOURCELLS_H
