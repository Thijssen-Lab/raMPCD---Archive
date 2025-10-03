
#ifndef GRIDHANDLER_H
#define GRIDHANDLER_H

#include <Cabana_Core.hpp>

#include "Core/Context/SimContext.h"
#include "Core/GridHandler/Types/CellCorner.h"

/*!
    @brief Class that manages the MPCD grid and grid-related operations.

    @tparam TMemSpace Memory space used for the grid operations. Defaults to the memory space of the default execution space.

    @details Handles most grid-related operations. Namely, performing the Galilean shift, binning operations, and
    computing local cell properties.
*/
template <typename TMemSpace = Kokkos::DefaultExecutionSpace::memory_space>
class GridHandler {
public:
/*!
    @brief Primary constructor for the grid handler class

    @details This constructor initialises the grid handler with the provided context, then proceeds to initialise its
    functionality
*/
    explicit GridHandler(SimContext<> &ctx) : ctx_(ctx) {};
    void initialiseGridAndCells();

    // Grid shifting
    void gridShiftParticles(bool shiftForward = true);

    // Binning operations
    void binParticles();
    // Getters relating to the grid state
    /// @brief Returns the number of cells in the grid, including padding
    size_t getNumCells() const {
        return gridList_.totalBins();
    }
    /// @brief Gets the padding mask for the grid cells (as a host mirror view)
    hBoolView getPaddingMask() const {
        hBoolView toReturn = Kokkos::create_mirror_view(paddingMask_);
        Kokkos::deep_copy(toReturn, paddingMask_);
        return toReturn;
    }
    /// @brief Returns the number of padding cells in the grid
    size_t getPaddingCells() const {
        return paddingCells_;
    }
    CellCornerList getCellCornerInformation();

    // Updating cell properties
    void updateCellProperties();

private:
    // Context and grid metadata
    SimContext<> &ctx_;
    bool gridInitialised_ = false;  ///< Whether the grid has been initialised
    void ensureInitialised() const;

    // Grid shifting
    bool isShifted_ = false;  ///< Whether the grid is currently shifted
    scal3 generatedShift_ = {0.0, 0.0, 0.0};  ///< Vector generated for shifting the grid
    void generateShiftVector();
    void applyShiftVector(scal3 shift) const;

    // Binning
    Cabana::LinkedCellList<TMemSpace, scal> gridList_; ///< Internal linked cell list for binning particles
    void updateGridList();
    void handleOOBParticles();
    // Grid building properties
    scal3 gridLowerBound_ = {0.0, 0.0, 0.0};  ///< Lower bound of the grid
    scal3 gridUpperBound_ = {0.0, 0.0, 0.0};  ///< Upper bound of the grid
    const scal3 gridStride_ = {1.0, 1.0, 1.0};  ///< Stride of the grid in each dimension
    // Padding related properties
    size_t paddingCells_ = 0;  ///< Number of padding cells in the grid
    dBoolView paddingMask_;  ///< Mask indicating which cells are padding cells
};



#endif //GRIDHANDLER_H
