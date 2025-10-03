#include "AbstractBoundary.h"

#include <Math/bool.h>
#include <Math/rand.h>
#include <Utils/kokkos_helpers.h>

#include "Kernel_ApplyBoundaryRules.h"
#include "Kernel_ConstructNeighbourCells.h"
#include "Kernel_UpdateNeighbourParticles.h"

/*!
    @brief Initialises the boundary

    @details Uses the provided simcontext pointer and yaml node to initialise the boundary. This includes allocating
    and setting the internal state.
    @param ctx Pointer to the main simulation context
    @param node YAML node containing the boundary configuration (same level as the "Name" key)
    @param cellCorners AoSoA containing the cell corner positions and their corresponding cardinal grid indices (used for neighbour list construction)
    @param boundaryNumber Unique integer ID for this boundary (used for logging)

    @note Because of circular dependencies, when this is called, the total particle count in the system is not yet known.
    Therefore, state vectors that depend on the total particle count are allocated in allocateState().
*/
void AbstractBoundary::initialise(SimContext<>* ctx, const YAML::Node& node, CellCornerList cellCorners,
                                  const size_t boundaryNumber) {
    // Set internal state
    ctx_ = ctx;
    name_ = node["Name"].as<std::string>();
    boundaryID_ = boundaryNumber;
    boundaryIdentifier_ = "Boundary-" + name_ + "-" + std::to_string(boundaryID_);
    cellCorners_ = cellCorners;
    configNode_ = node;

    // Set dynamical properties from YAML node
    // position
    if (!node["Q"]) {
        throw std::runtime_error("No 'Q' node provided for boundary " + boundaryIdentifier_);
    }
    if (node["Q"].size() < ctx_->simParam.dim) {
        throw std::runtime_error("'Q' node for boundary " + boundaryIdentifier_ +
                                 " has insufficient dimensions. Must be at least the size of the dimension.");
    }
    for (size_t d = 0; d < ctx_->simParam.dim; ++d) {
        Q[d] = node["Q"][d].as<scal>();
    }
    if (node["V"]) { // velocity
        if (node["V"].size() < ctx_->simParam.dim) {
            throw std::runtime_error("'V' node for boundary " + boundaryIdentifier_ +
                                     " has insufficient dimensions. Must be at least the size of the dimension.");
        }
        for (size_t d = 0; d < ctx_->simParam.dim; ++d) {
            V[d] = node["V"][d].as<scal>();
        }
    }
    if (node["U"]) { // orientation
        if (node["U"].size() != _3D) {
            throw std::runtime_error("'U' node for boundary " + boundaryIdentifier_ +
                                     " must have exactly 3 components.");
        }
        for (int d = 0; d < _3D; ++d) {
            U[d] = node["U"][d].as<scal>();
        }
    }
    if (node["W"]) { // angular velocity
        if (node["W"].size() != _3D) {
            throw std::runtime_error("'W' node for boundary " + boundaryIdentifier_ +
                                     " must have exactly 3 components.");
        }
        for (int d = 0; d < _3D; ++d) {
            W[d] = node["W"][d].as<scal>();
        }
    }

    // Set BoundaryProperties struct from YAML node
    if (node["Grav"]) { // gravity
        if (node["Grav"].size() != _3D) {
            throw std::runtime_error("'Grav' node for boundary " + boundaryIdentifier_ +
                                     " must have exactly 3 components.");
        }
        for (int d = 0; d < _3D; ++d) {
            boundaryProps_.grav[d] = node["Grav"][d].as<scal>();
        }
    }
    if (node["Mobile"]) { // mobility
        boundaryProps_.mobile = node["Mobile"].as<bool>();
        if (boundaryProps_.mobile && !mobileAllowed()) {
            throw std::runtime_error("Boundary " + boundaryIdentifier_ +
                                     " is mobile, but motility is not allowed for this boundary type.");
        }
    }
    if (!node["Mass"] && boundaryProps_.mobile) { // mass
        throw std::runtime_error("No 'Mass' node provided for mobile boundary " + boundaryIdentifier_);
    }
    else if (node["Mass"]) {
        boundaryProps_.mass = node["Mass"].as<scal>();
        if (boundaryProps_.mass <= 0.0) {
            throw std::runtime_error("Boundary " + boundaryIdentifier_ + " has non-positive mass.");
        }
    }

    // Collision properties
    if (node["MVN"]) { // normal velocity multiplier
        boundaryProps_.MVN = node["MVN"].as<scal>();
    }
    if (node["MVT"]) { // tangential velocity multiplier
        boundaryProps_.MVT = node["MVT"].as<scal>();
    }
    if (node["AVN"]) { // normal velocity adder
        boundaryProps_.AVN = node["AVN"].as<scal>();
    }
    if (node["AVT"]) { // tangential velocity adder
        boundaryProps_.AVT = node["AVT"].as<scal>();
    }

    // allocate state vectors - THESE WILL BE WRONG DUE TO CIRCULAR DEPENDENCIES
    d_neighbourCellMask = dBoolView(boundaryIdentifier_ + ": NeighbourCellMask", ctx_->simParam.numCells);
    d_neighbourParticleMask = dBoolView(boundaryIdentifier_ + ": NeighbourParticleMask", ctx_->simParam.totalPop);
    d_collidedParticleMask = dBoolView(boundaryIdentifier_ + ": CollidedParticleMask", ctx_->simParam.totalPop);
    d_crossTimes = dScalView(boundaryIdentifier_ + ": CrossTimes", ctx_->simParam.totalPop);
    d_boundaryNormals = dScal3View(boundaryIdentifier_ + ": BoundaryNormals", ctx_->simParam.totalPop);
    d_boundaryTangents = dScal3View(boundaryIdentifier_ + ": BoundaryTangents", ctx_->simParam.totalPop);

    // call abstract initialisation method and prepare boundary
    parseInitAbstractBoundary(configNode_);
    resetState();
    updateNeighbourCells();
}

/*!
    @brief Allocates state vectors that depend on the total particle count

    @details Because of circular dependencies, the total particle count is not known at the time of initialisation.
    This function is called later in the initialisation stack, once the total particle count is known.
*/
void AbstractBoundary::allocateState() {
    // allocate state vectors
    d_neighbourCellMask = dBoolView(boundaryIdentifier_ + ": NeighbourCellMask", ctx_->simParam.numCells);
    d_neighbourParticleMask = dBoolView(boundaryIdentifier_ + ": NeighbourParticleMask", ctx_->simParam.totalPop);
    d_collidedParticleMask = dBoolView(boundaryIdentifier_ + ": CollidedParticleMask", ctx_->simParam.totalPop);
    d_crossTimes = dScalView(boundaryIdentifier_ + ": CrossTimes", ctx_->simParam.totalPop);
    d_boundaryNormals = dScal3View(boundaryIdentifier_ + ": BoundaryNormals", ctx_->simParam.totalPop);
    d_boundaryTangents = dScal3View(boundaryIdentifier_ + ": BoundaryTangents", ctx_->simParam.totalPop);

    // call abstract initialisation method and prepare boundary
    parseInitAbstractBoundary(configNode_);
    resetState();
    updateNeighbourCells();
}

/*!
    @brief Resets the internal state of the boundary between timesteps

    @details Resets the delta velocity and delta angular velocity to zero, resets common state vectors, and then calls
    the abstract reset function for derived classes to reset their own state.
*/
void AbstractBoundary::resetState() {
    // reset deltas
    for (int d = 0; d < _3D; ++d) {
        dV[d] = 0.0;
        dW[d] = 0.0;
    }

    // reset collision related state vectors
    Kokkos::deep_copy(d_collidedParticleMask, false);
    Kokkos::deep_copy(d_crossTimes, 0.0);
    Kokkos::deep_copy(d_boundaryNormals, 0.0);
    Kokkos::deep_copy(d_boundaryTangents, 0.0);
    Kokkos::fence();  // ensure all copies are done before proceeding

    resetAbstractState(); // call the abstract reset method
}

/*!
    @brief Main interface function to evaluate particle-boundary collisions for this individual boundary

    @details Makes use of private concrete member functions, and abstract member functions (to be implemented by
    specific boundaries), to evaluate the collisions between MCPD particles and the boundary. The main steps are:
    1. If the boundary is mobile, then update the neighbour cell mask
    2. Using the neighbour cell mask, identify the neighbour particles and update the neighbour particle mask
    3. Check collisions of the neighbouring particles against the boundary, updating the collided particle mask
    4. For collided particles, compute the cross times, and collision point normals and tangents
    5. For collided particles, apply the collision rules (rewind, apply collision rules, forward wind)

    @see updateNeighbourCells()
    @see updateNeighbourParticles()
    @see checkAbstractCollisions()
    @see computeAbstractCollisionProperties()
*/
void AbstractBoundary::checkParticleCollisions() {
    resetState(); // reset the boundary state for this timestep

    if (boundaryProps_.mobile) updateNeighbourCells(); // need to update the neighbour mask if boundary is mobile

    // Now, using the neighbour cell mask, update the neighbour particle mask - Needs to be done every timestep, as
    // particles can move between cells
    updateNeighbourParticles();

    // Check collisions of particles in the neighbour particle mask against the boundary
    // get positions as a view
    dScal3View pPos = dScal3View(boundaryIdentifier_ + ": ParticlePositions", ctx_->simParam.totalPop);
    auto pPosSlice = Cabana::slice<PMem::Q>(ctx_->particleList);
    // Cabana::copySliceToView(pPos, pPosSlice, 0, ctx_->simParam.totalPop);
    copySlice2ToView(pPos, pPosSlice);  //HACK: Cabana::copySliceToView seems to have issues in cuda release builds
    // construct mask using the neighbour particle mask
    LoopMask neighbourParticleLoopMask(d_neighbourParticleMask);
    neighbourParticleLoopMask.init();
    // check collisions
    checkAbstractCollisions(pPos, neighbourParticleLoopMask, d_collidedParticleMask);
    #ifdef DEBUG_BUILD
    Logger::Log().logLine(LogLevel::Debug,
                          boundaryIdentifier_ + " - Number of collided particles: " +
                              std::to_string(Math::Bool::countTrue(d_collidedParticleMask)));
    #endif
    Kokkos::fence(); // ensure all operations are done before proceeding

    // Prepare the collided particle loop mask, which is used henceforth
    LoopMask collidedParticleLoopMask(d_collidedParticleMask);
    collidedParticleLoopMask.init();

    // Now compute cross times, and surface normals and tangents, buffering them for the next step
    // This is abstract, since it depends on the boundary shape
    computeAbstractCollisionProperties(collidedParticleLoopMask, d_crossTimes, d_boundaryNormals, d_boundaryTangents);
    Kokkos::fence(); // ensure all operations are done before proceeding

    // Check for debug builds only - Ensure cross times are valid
    #ifdef DEBUG_BUILD
    auto localCrossTimes = d_crossTimes;  // I don't want to make a new kernel functor just for this, so local copy it is
    Kokkos::parallel_for(
        boundaryIdentifier_ + ": checkParticleCollisions: Checking cross times are valid",
        collidedParticleLoopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int maskedIdx) {
            int cIdx = collidedParticleLoopMask.getGlobalID(maskedIdx);
            if (localCrossTimes(cIdx) < 0.0) {
                printf("\tNegative cross time detected for particle %d: %f\n", cIdx, localCrossTimes(cIdx));
            }
        }
    );
    #endif

    // Using the buffered state vectors, now apply the boundary rules to the collided particles
    applyBoundaryRules(collidedParticleLoopMask);
    Kokkos::fence(); // ensure all operations are done before proceeding
}

/*!
    @brief Applies phantom particles for the given boundary

    @details In MPCD, phantom particles are required for cells which are intersected by a boundary (ie, are in the
    neighbour list) that are mobile to ensure correct viscosity. This correction is applied directly to that cell's VCM.

    @see https://arxiv.org/pdf/0808.2157, page 39
*/
void AbstractBoundary::tryApplyPhantomParticles() {
    if (!boundaryProps_.mobile) return;  // only need to run this routine for mobile boundaries

    auto cPop = Cabana::slice<CMem::Pop>(ctx_->cellList);
    auto cVcm = Cabana::slice<CMem::VCM>(ctx_->cellList);

    // iterate over neighbour cells, since those are the only ones that intersect the boundary
    LoopMask neighbourCellLoopMask(d_neighbourCellMask);
    neighbourCellLoopMask.init();
    auto genPool = ctx_->randPool;
    scal globalAvNumDens = ctx_->simParam.numberDensity;
    int dim = ctx_->simParam.dim;
    Kokkos::parallel_for(
        "AbstractBoundary: applyPhantomParticles: Applying phantom particles to neighbour cells",
        neighbourCellLoopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int maskedIdx) {
            int cIdx = neighbourCellLoopMask.getGlobalID(maskedIdx);
            auto gen = genPool.get_state();

            // check if phantom particles need to be applied (non-empty cell AND less than global average number dens)
            if (cPop(cIdx) > 0 && cPop(cIdx) < globalAvNumDens) {
                for (int d = 0; d < dim; ++d) {
                    scal diff = globalAvNumDens - cPop(cIdx);
                    scal rescaledVCM = cVcm(cIdx, d) * cPop(cIdx);
                    scal generated = Math::Rand::genMB(gen, KBT, 1.0) * diff;  // multiply by diff as analogue to generating diff numbers
                    rescaledVCM += generated;
                    cVcm(cIdx, d) = rescaledVCM / globalAvNumDens;  // rescale back to VCM
                }
            }

            genPool.free_state(gen);
        }
    );
}

/*!
    @brief Updates the neighbour cell mask for the boundary

    @details Uses the cell corners, from initialisation, to check which cells are neighbouring the boundary.
    Each corner of a cell is checked for collision against the boundary. If it is found inside the boundary, then that
    means that all cells surrounding that corner are neighbouring the boundary. Using cell corner information, the
    cell neighbour mask is updated.

    @note Intended to be run only once for immobile boundaries, and once per timestep for mobile boundaries.
*/
void AbstractBoundary::updateNeighbourCells() {
    // Get slices of the cell corner AoSoA
    auto cornerPos = Cabana::slice<CCMem::Q>(cellCorners_);
    auto cornerNeighCount = Cabana::slice<CCMem::NeighCount>(cellCorners_);
    auto cornerNeighCells = Cabana::slice<CCMem::NeighCells>(cellCorners_);

    // Prepare arguments for checking collisions of cell corner particles against the boundary
    auto cornerPosView = dScal3View("AbstractBoundary: updateNeighbourMask: CornerPos", cellCorners_.size());
    Kokkos::fence();
    // Cabana::copySliceToView(cornerPosView, cornerPos, 0, cellCorners_.size());
    copySlice2ToView(cornerPosView, cornerPos);  //HACK: Cabana::copySliceToView seems to have issues in cuda release builds
    dBoolView cornerCollidedMask("AbstractBoundary: updateNeighbourMask: CornerCollidedMask", cellCorners_.size());
    // Check which cell corners are colliding with the boundary
    checkAbstractCollisions(cornerPosView, LoopMask::GetConstantMask(true, cellCorners_.size()), cornerCollidedMask);
    Kokkos::fence(); // ensure all operations are done before proceeding

    // Now, need to use the collided corners to construct the neighbour cell mask. So iterate over the corners detected
    // to have collided
    LoopMask cornerCollidedLoopMask(cornerCollidedMask);
    cornerCollidedLoopMask.init();
    Kernel_ConstructNeighbourCells constructNeighCells( // kernel to construct the neighbour cell mask
        cornerNeighCount, cornerNeighCells, cornerCollidedLoopMask, d_neighbourCellMask);
    Kokkos::parallel_for("AbstractBoundary: updateNeighbourMask: Updating the neighbour cell mask",
                         cornerCollidedLoopMask.getRangePolicy(), constructNeighCells);
    Kokkos::fence();
}

/*!
    @brief Uses the neighbour cell mask to determine which particles are neighbours (ie, in neighbouring cells)

    @details Iterates over all particles, identifying their cell. If that cell is marked as a neighbour cell (true in
    the d_neighbourCellMask state vector), then the particle is likewise marked as a neighbour particle.

    @note Intended to be run every timestep, after the neighbour cell mask is updated
*/
void AbstractBoundary::updateNeighbourParticles() {
    auto pCell = Cabana::slice<PMem::Cell>(ctx_->particleList);
    Kernel_UpdateNeighbourParticles updateNeighParticlesKernel(pCell, d_neighbourParticleMask, d_neighbourCellMask);

    Kokkos::parallel_for(
        "AbstractBoundary: updateNeighbourParticles: Updating the neighbour particle mask",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        updateNeighParticlesKernel
    );
}

/*!
    @brief Applies the boundary rules to all particles that have collided with the boundary this timestep

    @details Launches the Kernel_ApplyBoundaryRules functor. For each particle that has collided (as indicated by the
    collidedMask), the following steps are performed:
    1. Using the cross time, "rewind" the particle back to the collision point
    2. Using the boundary properties, compute the new particle properties by projecting them on the normal and tangent
       directions, applying the multipliers, then recombining them
    3. "Forward wind" the particle to the end of the timestep using the cross time

    @param collidedMask LoopMask corresponding to the particles that have collided with the boundary this timestep

    @see Kernel_ApplyBoundaryRules
*/
void AbstractBoundary::applyBoundaryRules(LoopMask collidedMask) {
    // Prepare the kernel for launch
    auto pPos = Cabana::slice<PMem::Q>(ctx_->particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx_->particleList);
    Kernel_ApplyBoundaryRules applyRulesKernel(
        pPos, pVel, collidedMask, boundaryProps_, d_crossTimes, d_boundaryNormals, d_boundaryTangents,
        ctx_->simParam.dim
    );
    Kokkos::parallel_for(
        "AbstractBoundary: applyBoundaryRules: Applying boundary rules to collided particles",
        collidedMask.getRangePolicy(),
        applyRulesKernel
    );
    Kokkos::fence();
}
