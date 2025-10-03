#include "GridHandler.h"
#include "IO/Logger/Logger.h"
#include "Math/bool.h"
#include "Math/vector.h"

#include "Core/GridHandler/Kernels/Kernel_ApplyShiftVector.h"
#include "Core/GridHandler/Kernels/Kernel_GetOOBParticleMask.h"


/*!
    @brief Initialise the MPCD grid, and the MPCD cells in the simulation

    @details
    Initialises the necessary grid state variables, and then initialises the cell AoSoA in the simulation context.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::initialiseGridAndCells() {
    // prepare grid, and get grid metadata
    gridLowerBound_[0] = -1.0;  // Lower bounds of the grid
    gridLowerBound_[1] = -1.0;
    gridLowerBound_[2] = (ctx_.simParam.dim == _3D ? -1.0 : 0.0);  // include padding on z dimension if 3D, otherwise just set to 0.0
    gridUpperBound_[0] = ctx_.simParam.simDomain[0] + 1.0;  // Upper bounds of the grid
    gridUpperBound_[1] = ctx_.simParam.simDomain[1] + 1.0;
    gridUpperBound_[2] = (ctx_.simParam.dim == _3D ? ctx_.simParam.simDomain[2] + 1.0 : 1.0);  // include padding on z dimension if 3D, otherwise just set to 1.0

    // Create some virtual particle data and use this to generate grid metadata (cabana quirk)
    Cabana::AoSoA<ParticleDataTypes, TMemSpace> virtualParticles("GridHandler: VirtualParticles", 1);
    auto virtPos = Cabana::slice<PMem::Q>(virtualParticles);
    gridList_ = Cabana::LinkedCellList<TMemSpace, scal>(virtPos, gridStride_, gridLowerBound_, gridUpperBound_);
    ctx_.simParam.numCells = gridList_.totalBins();  // Get the number of cells in the grid, including padding

    // construction of the padding mask
    paddingMask_ = dBoolView("GridHandler:PaddingMask", ctx_.simParam.numCells);
    size_t nCellX = gridList_.numBin(0);
    size_t nCellY = gridList_.numBin(1);
    size_t nCellZ = gridList_.numBin(2);
    int dim = ctx_.simParam.dim;
    Kokkos::parallel_for("GridHandler: Initialise padding mask",
        ctx_.simParam.numCells,
        KOKKOS_CLASS_LAMBDA(const int bin) {
            int i, j, k;
            gridList_.ijkBinIndex(bin, i, j, k);  // make sure this is device-callable
            bool isPadding = (i == 0 || i == nCellX - 1 ||
                              j == 0 || j == nCellY - 1);

            if (dim == _3D) {
                isPadding = isPadding || (k == 0 || k == nCellZ - 1);
            }

            paddingMask_(bin) = isPadding;
        }
    );
    Kokkos::fence(); // ensure mask is fully initialized before use
    paddingCells_ = Math::Bool::countTrue(paddingMask_);

    // initialise the cell AoSoA
    ctx_.cellList = Cabana::AoSoA<CellDataTypes, TMemSpace>(
        "CellList", ctx_.simParam.numCells
    );  // population of this will take place in the first actual binning operation (at the end of this function)
    // store the grid ijk metadata into the cell AoSoA
    auto cellXYZ = Cabana::slice<CMem::XYZ>(ctx_.cellList);
    auto simParam = ctx_.simParam;  // make local simparam copy (for cuda copy)
    Kokkos::parallel_for(
        "GridHandler: Initialise cell positions",
        Kokkos::RangePolicy(0, simParam.numCells),
        KOKKOS_CLASS_LAMBDA (const size_t bin) {
            if (bin >= simParam.numCells) return;  // safety check
            int i, j, k = 0;
            gridList_.ijkBinIndex(bin, i, j, k);

            // assign cell position taking padding into account
            cellXYZ(bin, 0) = i - 1;
            cellXYZ(bin, 1) = j - 1;
            cellXYZ(bin, 2) = (simParam.dim == _3D) ? k - 1 : 0;  // z is 0 in 2D
        }
    );

    gridInitialised_ = true;

    Logger::Log().logLine(LogLevel::Debug,
        "GridHandler: Grid initialised with " + std::to_string(ctx_.simParam.numCells) +
        " total cells (of which " + std::to_string(paddingCells_) + " are padding)"
    );
}

/*!
    @brief Performs the Gallilean grid shift operation

    @param shiftForward Whether to shift the grid forward (positive shift vector) or backward.

    @details To preserve Galilean invariance, it is necessary to shift the grid by some random vector in [0, 1)^3 every
    timestep, shifting it back by the same vector after the collision operation. This performs the grid shift forward
    or backward by shifting the particles in the grid, rather than moving the grid itself.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::gridShiftParticles(bool shiftForward) {
    ensureInitialised();

    // Errors first - If you think you want to shift the grid the wrong way, throw an error
    if (shiftForward && isShifted_) {
        throw std::runtime_error("Grid is already shifted forward, cannot shift again.");
    } else if (!shiftForward && !isShifted_) {
        throw std::runtime_error("Grid is not shifted, cannot shift backward.");
    }

    if (shiftForward) {
        // If shifting forward, generate the shift vector, then apply
        Logger::Log().logLine(LogLevel::Debug, "Performing grid shift forward.");
        generateShiftVector();
        applyShiftVector(generatedShift_);
        isShifted_ = true;
    } else {
        // If shifting backward, apply the negative of the shift vector
        Logger::Log().logLine(LogLevel::Debug, "Performing grid shift backward.");
        scal3 backwardShift;
        Math::Vec::scale(-1.0, generatedShift_, backwardShift);
        applyShiftVector(backwardShift);
        isShifted_ = false;
    }
}

/*!
    @brief Performs the MPCD binning operation

    @details This bins the particles into cells based on their positions, then updates the internal variables used to
    track grid information in both the particles and the cells. Finally, it updates the local cell properties now that a
    new binning has been performed.

    @see updateCellProperties()
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::binParticles() {
    ensureInitialised();

    Logger::Log().logLine(LogLevel::Debug, "GridHandler: binParticles: Binning particles into cells");

    handleOOBParticles(); // check if any particles are out of bounds - the grid list will not build otherwise!
    updateGridList(); // update the grid list object itself

    // need to update the particle and cell properties:
    // particles need to know which cell index they belong to
    auto pCellIndices = Cabana::slice<PMem::Cell>(ctx_.particleList);
    Kokkos::parallel_for(
        "GridHandler: Update particle cell indices after binning",
        Kokkos::RangePolicy(0, ctx_.particleList.size()),
        KOKKOS_CLASS_LAMBDA(const int i) {
            pCellIndices(i) = gridList_.getParticleBin(i);
        }
    );

    // cells need to know how many particles are in them, and at which indices does each cell begin before the next
    auto cPop = Cabana::slice<CMem::Pop>(ctx_.cellList);
    auto cPartStart = Cabana::slice<CMem::PartStart>(ctx_.cellList);
    Kokkos::parallel_for(
        "GridHandler: Update cell populations and particle start indices after binning",
        Kokkos::RangePolicy(0, ctx_.simParam.numCells),
        KOKKOS_CLASS_LAMBDA(const int cCardinal) {
            // for whatever reason, there's no way to get the binning information from the cardinal index, only the ijk
            int i, j, k;
            gridList_.ijkBinIndex(cCardinal, i, j, k);

            cPop(cCardinal) = gridList_.binSize(i, j, k);
            cPartStart(cCardinal) = gridList_.binOffset(i, j, k);
        }
    );

    // finally update local cell properties using the updated grid list
    updateCellProperties();
}

/*!
    @brief Constructs a list of cell corners and their neighbour cells

    @details Primarily used by the boundaries to construct neighbour lists for collision.

    @return An AoSoA containing the cell corner information.
 */
template <typename TMemSpace>
CellCornerList GridHandler<TMemSpace>::getCellCornerInformation() {
    ensureInitialised();

    Logger::Log().logLine(LogLevel::Debug,
        "GridHandler: Constructing cell corner information"
    );

    // get number of corners in the domain
    const int xCells = gridList_.numBin(0);
    const int yCells = gridList_.numBin(1);
    const int zCells = (ctx_.simParam.dim == _3D) ? gridList_.numBin(2) : 1;
    const int xCorners = xCells + 1;
    const int yCorners =yCells + 1;
    const int zCorners = (ctx_.simParam.dim == _3D) ? zCells + 1 : 1;
    const size_t numCorners = xCorners * yCorners * zCorners;

    // construct the cell corner list
    CellCornerList cellCorners("GridHandler:CellCornerList", numCorners);
    auto cornerPos = Cabana::slice<CCMem::Q>(cellCorners);
    auto cornerNeighCount = Cabana::slice<CCMem::NeighCount>(cellCorners);
    auto cornerNeighCells = Cabana::slice<CCMem::NeighCells>(cellCorners);
    int dim = ctx_.simParam.dim;

    /*
        This algorithm has been a huge pain, so I'm sketching it here as a comment to help. Sketch is in 2D, but assume
        that the third dimension extends into the monitor.

        ^ y
        |
        -----> x

        *-------*  Assuming this is cell i,j,k=0,0,0
        |       |
        |       |
        X-------*
        ^
        and this is corner cx,cy,cz=0,0,0

        The key observations that form this algorithm are:
        - There can be at most 2^d cells connected to a corner in d dimensions
        - The corner at cx,cy,cz is connected to the cell at i,j,k with the same indices
            - EXCEPT if any of cx, cy, cz are greater than the number of cells in that dimension
                - I'm denoting this the "upper bound corner" case, since the world position of this cell's CoM is larger
                than the corner world position
        - All other corner neighbours are connected with lower index cells
            - ie, cx,cy,cz COULD BE connected to i-1,j-1,k-1 at most
                - but ONLY if the resulting cell indices are all greater than zero (the "lower bound corner" case)
        - So iterating over all combination of deltas in [0, 1), checking that c_ + d_ > 0, should be able to find
        neighbours
    */

    // To construct, iterate over each corner index across multiple axes (cx, cy, cz)
    Kokkos::parallel_for(
        "GridHandler: Construct cell corner list",
        Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {xCorners, yCorners, zCorners}),
        KOKKOS_CLASS_LAMBDA(const int cx, const int cy, const int cz) {
            // construct cardinal CORNER index
            const int cornerIdx = cx + cy * xCorners + cz * xCorners * yCorners;

            // get world coordinates of the corner
            const scal worldX = static_cast<scal>(cx - 1); // -1 to account for padding
            const scal worldY = static_cast<scal>(cy - 1);
            const scal worldZ = (dim == _3D) ? static_cast<scal>(cz - 1) : 0.0;

            int neighbourCount = 0; // running count of neighbour cells - will apply this later

            // need to search the nearby 2^d cells
            for (int dx = 0; dx <= 1; ++dx) for (int dy = 0; dy <= 1; ++dy) for (int dz = 0; dz <= 1; ++dz) {
                if (dim == _2D && dz == 1) continue; // skip if in 2D and dz == 1

                // lower bound check
                if (cx - dx < 0 || cy - dy < 0 || (dim == _3D && cz - dz < 0)) {
                    continue; // skip this iteration if any index is out of bounds
                }

                // upper bound check
                if (cx - dx >= xCells || cy - dy >= yCells || (dim == _3D && cz - dz >= zCells)) {
                    continue; // skip this iteration if any index is out of bounds
                }

                // if we reach here, then the cell is valid - get its cardinal index
                const int neighCellIdx = gridList_.cardinalBinIndex(cx - dx, cy - dy, (dim == _3D) ? cz - dz : 0);
                cornerNeighCells(cornerIdx, neighbourCount) = neighCellIdx;
                neighbourCount++;
            }

            // finally set the corner position and neighbour count
            cornerPos(cornerIdx, 0) = worldX;
            cornerPos(cornerIdx, 1) = worldY;
            cornerPos(cornerIdx, 2) = worldZ;
            cornerNeighCount(cornerIdx) = neighbourCount;
        }
    );

    return cellCorners;
}

/*!
    @brief This computes the local physical properties of each cell in the grid.

    @details This computes the members of the cell tuples (specified in Core/MPCDTypes/Cell.h) for each cell in the
    grid that are NOT related to binning (ie, no population, start index, or grid XYZ coordinates). These are
    effectively the "physical properties" of each cell, such as the total mass, moment of inertia, and the center of
    mass velocity.

    @note This method is public, but is intended to be called immediately following binning operations. By default, it
    will be called at the end of binParticles().

    @note To minimise issues with warp divergence, the methods called here should NOT use any "particle in cell"
    sub-loops, rather iterating over the global particle list. See the developer guide for details.

    @see binParticles()
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::updateCellProperties() {
    ensureInitialised();

    /*
        An important reminder:
        All functions here should avoid using parallelised "particle in cell" loops. Instead, make use of parallelised
        for loops over the global particle list, and store relevant data in an atomic buffer view.
    */

    // get all particle data as slices (for convenience)
    auto pPos = Cabana::slice<PMem::Q>(ctx_.particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx_.particleList);
    auto pSpecies = Cabana::slice<PMem::Spec>(ctx_.particleList);
    auto pCellIdx = Cabana::slice<PMem::Cell>(ctx_.particleList);

    // Create some (atomic) views as buffers to store the cell properties as we iterate over particles
    Kokkos::View<scal*, TMemSpace> cellMassBuffer("GridHandler:CellMassBuffer", ctx_.simParam.numCells);
    Kokkos::View<scal3*, TMemSpace> cellCOMBuffer("GridHandler:CellCOMBuffer", ctx_.simParam.numCells);
    Kokkos::View<scal3*, TMemSpace> cellVCMBuffer("GridHandler:CellVCMBuffer", ctx_.simParam.numCells);
    // note: inertia is being handled later (because it depends on the CoM position), so not introducing it now

    // iterate over all particles and write as necessary to the buffers
    const int dim = ctx_.simParam.dim;  // convenience alias for the dimension
    auto d_specList = ctx_.speciesList;  // convenience alias for the species list
    Kokkos::parallel_for(
        "GridHandler:updateCellProperties: First particle loop for trivial cell properties",
        Kokkos::RangePolicy(0, ctx_.particleList.size()),
        KOKKOS_LAMBDA(const int pIdx) {
            int cellIdx = pCellIdx(pIdx);  // get the cell index for this particle

            // add trivial quantities to the buffers
            // mass
            int pSpecIdx = pSpecies(pIdx);
            scal pMass = d_specList(pSpecIdx).mass;
            Kokkos::atomic_add(&cellMassBuffer(cellIdx), pMass);
            // CoM and VCM
            for (int d = 0; d < dim; ++d) {
                Kokkos::atomic_add(&cellCOMBuffer(cellIdx, d), pPos(pIdx, d) * pMass);
                Kokkos::atomic_add(&cellVCMBuffer(cellIdx, d), pVel(pIdx, d) * pMass);
            }
        }
    );

    // get relevant cell data we need to update (as slices)
    auto cMass = Cabana::slice<CMem::M>(ctx_.cellList);
    auto cCOM = Cabana::slice<CMem::COM>(ctx_.cellList);
    auto cVCM = Cabana::slice<CMem::VCM>(ctx_.cellList);

    // update cell properties using the buffers (not forgetting to normalise CoM and VCM by mass)
    Kokkos::parallel_for(
        "GridHandler:updateCellProperties: Update cell properties for trivial properties",
        Kokkos::RangePolicy(0, ctx_.simParam.numCells),
        KOKKOS_LAMBDA(const int cIdx) {
            cMass(cIdx) = cellMassBuffer(cIdx);  // set the mass of the cell
            if (cMass(cIdx) > 0.0) {  // avoid division by zero
                for (int d = 0; d < dim; ++d) {
                    cCOM(cIdx, d) = cellCOMBuffer(cIdx, d) / cMass(cIdx);
                    cVCM(cIdx, d) = cellVCMBuffer(cIdx, d) / cMass(cIdx);
                }
            } else {
                // if mass is zero, set CoM and VCM to zero
                for (int d = 0; d < dim; ++d) {
                    cCOM(cIdx, d) = 0.0;
                    cVCM(cIdx, d) = 0.0;
                }
            }
        }
    );

    // handle inertia if required
    if (ctx_.simParam.requiredProperties.inertiaTensor) {
        // Now that COM position is found, can compute inertia tensors for each cell.
        Kokkos::View<scal*[3][3], TMemSpace> cellInertiaBuffer("GridHandler:CellInertiaBuffer", ctx_.simParam.numCells);
        Kokkos::parallel_for(
            "GridHandler:updateCellProperties: Particle loop for inertia",
            Kokkos::RangePolicy(0, ctx_.particleList.size()),
            KOKKOS_LAMBDA(const int pIdx) {
                scal pMass = d_specList(pSpecies(pIdx)).mass;
                int cIdx = pCellIdx(pIdx);  // get the cell index for this particle

                scal3 pRelPos = {0.0, 0.0, 0.0};  // relative position of the particle to the cell CoM
                for (int d = 0; d < dim; ++d) pRelPos[d] = pPos(pIdx, d) - cCOM(pCellIdx(pIdx), d);

                // compute moment of inertia tensor for this particle (upper triangle only)
                scal Ixx = pMass * (pRelPos[1] * pRelPos[1] + pRelPos[2] * pRelPos[2]);  // Ixx
                scal Iyy = pMass * (pRelPos[0] * pRelPos[0] + pRelPos[2] * pRelPos[2]);  // Iyy
                scal Izz = pMass * (pRelPos[0] * pRelPos[0] + pRelPos[1] * pRelPos[1]);  // Izz
                scal Ixy = pMass * pRelPos[0] * pRelPos[1];  // Ixy
                scal Ixz = pMass * pRelPos[0] * pRelPos[2];  // Ixz
                scal Iyz = pMass * pRelPos[1] * pRelPos[2];  // Iyz

                // now atomic add them to the cell buffer
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 0, 0), Ixx);
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 1, 1), Iyy);
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 2, 2), Izz);
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 0, 1), Ixy);
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 0, 2), Ixz);
                Kokkos::atomic_add(&cellInertiaBuffer(cIdx, 1, 2), Iyz);
            }
        );

        // now take symmetry of inertia into account, then update the cell inertia tensors
        auto cInertia = Cabana::slice<CMem::I>(ctx_.cellList);
        Kokkos::parallel_for(
            "GridHandler:updateCellProperties: Update cell inertia tensors",
            Kokkos::RangePolicy(0, ctx_.simParam.numCells),
            KOKKOS_LAMBDA(const int cIdx) {
                // first, handle symmetry directly in the buffer
                cellInertiaBuffer(cIdx, 0, 1) = -1.0 * cellInertiaBuffer(cIdx, 0, 1);  // Ixy
                cellInertiaBuffer(cIdx, 0, 2) = -1.0 * cellInertiaBuffer(cIdx, 0, 2);  // Ixz
                cellInertiaBuffer(cIdx, 1, 2) = -1.0 * cellInertiaBuffer(cIdx, 1, 2);  // Iyz
                // mirror to lower triangle (1.0 needed because this thing is still atomic!)
                cellInertiaBuffer(cIdx, 1, 0) = 1.0 * cellInertiaBuffer(cIdx, 0, 1);  // Iyx
                cellInertiaBuffer(cIdx, 2, 0) = 1.0 * cellInertiaBuffer(cIdx, 0, 2);  // Izx
                cellInertiaBuffer(cIdx, 2, 1) = 1.0 * cellInertiaBuffer(cIdx, 1, 2);  // Izy

                // now copy the buffer to the cell AoSoA
                for (int dx = 0; dx < _3D; ++dx) for (int dy = 0; dy < _3D; ++dy) {
                    cInertia(cIdx, dx, dy) = cellInertiaBuffer(cIdx, dx, dy);
                }
            }
        );
    }
}

/*!
    @brief Ensures that the grid is initialised before performing any operations

    @details This function checks if the grid is initialised, and throws an error if it is not. It is used to ensure that
    the grid is ready for operations such as binning, shifting, or updating cell properties.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::ensureInitialised() const {
    if (!gridInitialised_) {
        throw std::runtime_error("Grid is not initialised");
    }
}

/*!
    @brief Generates a random shift vector for the grid

    @details This generates a random shift vector in [0, 1)^d, which is used to shift the grid forward. The generated
    vector is stored in the `generatedShift` member variable.

    @note This function uses C++ `rand()`, rather than Kokkos, since this needs to be called on host.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::generateShiftVector() {
    for (size_t i = 0; i < ctx_.simParam.dim; ++i) {
        generatedShift_[i] = static_cast<scal>(rand()) / static_cast<scal>(RAND_MAX);  // Generate random number in [0, 1)
    }
}

/*!
    @brief Launches the functor that applies the given shift vector to all particles in the simulation.

    @param shift The shift vector to apply to the grid.

    @details This function applies the given shift vector to the particles in the grid, effectively shifting the grid
    by the given vector. The shift is applied by modifying the particle positions in the AoSoA.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::applyShiftVector(scal3 shift) const {
    auto particlePositions = Cabana::slice<PMem::Q>(ctx_.particleList); // slice of positions

    Kernel_ApplyShiftVector applyShiftFunctor(particlePositions, shift, ctx_.simParam.dim);
    Kokkos::parallel_for(
        "GridHandler: Particle grid shift",
        Kokkos::RangePolicy(0, particlePositions.size()),
        applyShiftFunctor
    );
}

/*!
    @brief Updates the internal grid list object

    @details
    This function updates the grid list object based on the current state of the particles in the simulation. Primarilly
    called by the public binParticles() function, but also called manually during initialisation to obtain grid
    information.

    @see binParticles()
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::updateGridList() {
    Logger::Log().logLine(LogLevel::Debug, "GridHandler: updateGridList: Updating grid list.");

    auto positions = Cabana::slice<PMem::Q>(ctx_.particleList);
    gridList_ = Cabana::LinkedCellList<TMemSpace, scal>(positions, gridStride_, gridLowerBound_, gridUpperBound_);
    // now reorder the particles to coalesce based on grid cell id
    Cabana::permute(gridList_, ctx_.particleList);
}

/*!
    @brief Checks for any particles that are out of bounds (OOB) of the MPCD grid

    @details
    This function checks if there are any particles that are outside the bounds of the MPCD grid, which is defined by
    the gridLowerBound_ and gridUpperBound_ variables. If any particles are found to be OOB, they will need to be
    randomly inserted back into the grid.
*/
template <typename TMemSpace>
void GridHandler<TMemSpace>::handleOOBParticles() {
    /*
        Cabana's grid list WILL segfault if you attempt to make it construct a grid list with even a single particle
        that is out of bounds (OOB) of the grid. For whatever reason, it does not handle this gracefully, so we need to
        do it.
    */

    // Prepare a loop to iterate over the positions, and a boolview that will record OOB particles
    auto pPos = Cabana::slice<PMem::Q>(ctx_.particleList);
    dBoolView outOfBoundsMask = dBoolView("GridHandler:handleOOBParticles: outOfBoundsMask", pPos.size());
    Kernel_GetOOBParticleMask getOOBMaskFunctor(
        pPos, outOfBoundsMask, gridLowerBound_, gridUpperBound_, ctx_.simParam.dim
    );
    Kokkos::parallel_for(
        "GridHandler:handleOOBParticles: Check for OOB particles",
        Kokkos::RangePolicy(0, pPos.size()),
        getOOBMaskFunctor
    );

    // now do a count
    size_t nOOB = Math::Bool::countTrue(outOfBoundsMask);  // count the number of OOB particles
    if (nOOB > 0) {
        Logger::Log().logLine(LogLevel::Critical, "GridHandler:handleOOBParticles: Found " +
            std::to_string(nOOB) + " particles out of bounds!");

        // iterate through and print positions of oob particles
        for (size_t i = 0; i < pPos.size(); ++i) {
            if (outOfBoundsMask(i)) {
                std::string posStr = "(";
                for (size_t d = 0; d < ctx_.simParam.dim; ++d) {
                    posStr += std::to_string(pPos(i, d));
                    if (d < ctx_.simParam.dim - 1) posStr += ", ";
                }
                posStr += ")";
                Logger::Log().logLine(LogLevel::Critical, "\t - Particle " + std::to_string(i) + " at position " + posStr);
            }
        }

        Logger::Log().logLine(LogLevel::Critical, "Exiting!");
        Kokkos::abort("Exit due to particles escaping the grid.");
        // TODO: for now, just exist the simulation if OOB particles are found.
        // In the future, this should be handled by randomly inserting the particles back into the grid using initialisers
    }
}

// predeclare the template instantiation for the default memory space
template class GridHandler<Kokkos::DefaultExecutionSpace::memory_space>;
