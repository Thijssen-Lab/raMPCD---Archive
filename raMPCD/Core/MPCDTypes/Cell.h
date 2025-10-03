#ifndef CELL_H
#define CELL_H

#include <Cabana_Core.hpp>

#include "Utils/types.h"

/// Data types for cells in Cabana methods
using CellDataTypes = Cabana::MemberTypes<
    size_t, // population
    size_t, // grid start index
    int[3], // position in grid (x, y, z) (can be negative for padding cells)
    scal, // mass
    scal3, // center of mass position
    scal[3][3], // moment of inertia
    scal3 // com velocity
>;

/// @brief Accessors for cell data
namespace CMem {
    enum CMen {
        Pop = 0,        ///< Total population of the cell (all species)
        PartStart = 1,  ///< Start index of the cell in the particle list
        XYZ = 2,        ///< Position of the cell in the grid (x, y, z). Can be negative for padding cells
        M = 3,          ///< Mass of the cell
        COM = 4,        ///< Center of mass position of the cell
        I = 5,          ///< Moment of inertia of the cell
        VCM = 6         ///< Center of mass velocity of the cell
    };
}

/// @brief Helper type corresponding to a cell
using Cell = Cabana::Tuple<CellDataTypes>;

#endif //CELL_H
