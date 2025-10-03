#ifndef CELLCORNER_H
#define CELLCORNER_H

#include <Cabana_Core.hpp>

#include "Utils/types.h"

/// Data types used to identify cell corners, used for computing cell neighbours to boundaries
using CellCornerDataTypes = Cabana::MemberTypes<
    scal3,  // Position
    int,    // Neighbour cell count
    int[8]  // Cardinal indices of neighbour cells
>;

/// Accessors for cell corner data
namespace CCMem {
    enum CCMem {
        Q = 0,         ///< Particle position
        NeighCount = 1,///< Number of neighbour cells
        NeighCells = 2 ///< Indices of neighbour cells
    };
}

using CellCornerList = Cabana::AoSoA<CellCornerDataTypes, Kokkos::DefaultExecutionSpace::memory_space>;

#endif //CELLCORNER_H
