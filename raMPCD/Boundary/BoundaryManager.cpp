#include "BoundaryManager.h"

#include <Math/bool.h>

#include "Utils/Factories/TypeFactory.h"

/*!
    @brief Prepares the boundary manager by reading the configuration and initialising the boundaries.

    @param boundaryConfig The YAML node containing the boundary configuration. ie, everything inside the "Boundary"
   section of the config file
*/
void BoundaryManager::prepareBoundaryManager(const YAML::Node& boundaryConfig, CellCornerList cellCorners) {
    cellCorners_ = cellCorners;

    // iterate over the boundary configuration and create and prepare the boundaries
    for (size_t boundaryNumber = 0; boundaryNumber < boundaryConfig.size(); ++boundaryNumber) {
        auto boundaryNode = boundaryConfig[boundaryNumber]; // get the specific boundary node

        if (!boundaryNode["Name"]) {
            throw std::runtime_error("Boundary configuration does not contain compulsory 'Name' field.");
        }
        std::string boundaryName = boundaryNode["Name"].as<std::string>();

        Logger::Log().logLine(LogLevel::Debug,
                              "BoundaryManager: prepareBoundaryManager: Preparing boundary name: " + boundaryName);

        // instantiate boundary and init it
        auto boundaryPtr = TypeFactory<AbstractBoundary>::instance().create(boundaryName);
        boundaryPtr->initialise(&ctx_, boundaryNode, cellCorners_, boundaryNumber);
        if (boundaryPtr->isMotile()) {
            hasMobileBCs_ = true;
        }
        boundaries_.push_back(std::move(boundaryPtr));
    }
}

/*!
    @brief Reinitialises boundaries after particles have been fully allocated

    @details Due to circular dependencies, when boundaries are first initialised, the total particle count in the system
    is not yet known. This function will now reinitialise the boundaries later in the initialisation stack.
*/
void BoundaryManager::reinitialiseBoundaries() {
    for (const auto& boundary : boundaries_) {
        boundary->allocateState();
    }
}

/*!
    @brief Main interface function for evaluating boundary interactions in the simulation

    @details For each boundary, resets its state, and then evaluates MPCD particle-boundary collisions for the boundary.
    If motile boundaries are present, then also evaluates motile boundary interactions.

    @see evaluateMotileBoundaryInteractions()
*/
void BoundaryManager::evaluateBoundaryInteractions() {
    for (const auto& boundary : boundaries_) {
        // Reset the boundary state for this timestep
        boundary->resetState();

        // evaluate MPCD particle-boundary collisions for this specific boundary
        boundary->checkParticleCollisions();
    }
}

/*!
    @brief Applies phantom particles for all boundaries in the system

    @details Iterates through all boundaries in the system, applying phantom particles for each one as necessary.
*/
void BoundaryManager::applyPhantomParticles() {
    for (const auto& boundary : boundaries_) {
        boundary->tryApplyPhantomParticles();
    }
}

/*!
    @brief Computes the accessible volume in the system using Monte Carlo sampling

    @details Randomly places points in the simulation domain, checking if they are within all boundaries. Uses the ratio
    of points inside the boundaries to the total number of points to compute the accessible volume.

    @return The accessible volume of the simulation.
*/
scal BoundaryManager::getAccessibleVolume() {
    Logger::Log().logLine(
        LogLevel::Debug,
        "BoundaryManager: getAccessibleVolume: Computing accessible volume using Monte Carlo sampling"
    );
    const size_t sampleMultiplier = 1000; // Number of sample points per cell in the domain
    const size_t nSamples = sampleMultiplier * ctx_.simParam.domainVolume; // number of sample points to use

    // datatypes used for the sampling
    dScal3View samplePoints("BoundaryManager: getAccessibleVolume: SamplePoints", nSamples); // random sample points
    dBoolView inaccessiblePointsMask("BoundaryManager: getAccessibleVolume: InsideMask",
                                     nSamples); // whether the sample point is inside ANY boundary
    Kokkos::deep_copy(inaccessiblePointsMask, false); // assume all points are accessible to start with
    Kokkos::fence(); // ensure all operations are done before proceeding

    // generate random sample points for each dimension
    auto simParam = ctx_.simParam; // capture simParam in lambda
    auto genPool = ctx_.randPool; // capture randPool in lambda
    Kokkos::parallel_for(
        "BoundaryManager: getAccessibleVolume: Generating random sample points",
        Kokkos::RangePolicy<>(0, nSamples),
        KOKKOS_LAMBDA(const int i) {
            auto gen = genPool.get_state();

            for (size_t d = 0; d < simParam.dim; ++d) {
                scal randVal = gen.drand(0, simParam.simDomain[d]);
                samplePoints(i, d) = randVal;
            }

            genPool.free_state(gen);
        }
    );

    // now, check the sample points against each boundary
    dBoolView collidedMask("BoundaryManager: getAccessibleVolume: CollidedMask",
                           nSamples); // mask for if the point collided with the current boundary
    LoopMask mask = LoopMask::GetConstantMask(true, nSamples); // full mask for all sample points out of laziness
    Kokkos::fence(); // ensure all operations are done before proceeding
    checkCollisionsAll(samplePoints, mask, inaccessiblePointsMask);

    // at end, do volume calculation
    size_t nInaccessible = Math::Bool::countTrue(inaccessiblePointsMask);
    size_t nAccessible = nSamples - nInaccessible;
    Logger::Log().logLine(
        LogLevel::Debug,
        "BoundaryManager: getAccessibleVolume: Number of accessible sample points: " + std::to_string(nAccessible) +
            " out of " + std::to_string(nSamples) + " total sample points.");
    scal accessibleFraction = static_cast<scal>(nAccessible) / static_cast<scal>(nSamples);
    scal accessibleVolume = accessibleFraction * ctx_.simParam.domainVolume;
    Logger::Log().logLine(LogLevel::Debug,
                          "BoundaryManager: getAccessibleVolume: Accessible volume is " +
                              std::to_string(accessibleVolume) +
                              " simulation units (accessible fraction = " + std::to_string(accessibleFraction) + ").");
    return accessibleVolume;
}

/*!
    @brief Checks if a set of points are colliding with any boundary

    @details Iterates through all boundaries in the system, checking if the given (masked) points are colliding with any
    of them.

    @param pPos View of the particle positions to check for collisions - Size N
    @param mask LoopMask corresponding to the particles to check for collisions
    @param collidedMask View of the mask to set for particles that collided, same indices as pPos - Size N
*/
void BoundaryManager::checkCollisionsAll(dScal3View pPos, LoopMask mask, dBoolView collidedMask) {
    Kokkos::deep_copy(collidedMask, false);  // assume no collisions to start with
    const int size = pPos.extent(0);

    dBoolView boundaryCollidedMask("BoundaryManager: checkCollisionsAll: BoundaryCollidedMask", size);
    for (const auto& boundary : boundaries_) {
        Kokkos::deep_copy(boundaryCollidedMask, false); // assume no collisions for this boundary to start with

        boundary->checkAbstractCollisions(pPos, mask, boundaryCollidedMask); // run the collision check

        // update the overall collided mask - if any point collided with the boundary, then it is marked as collided
        // this is equivalent to a logical OR operation
        auto tmp = Math::Bool::bOr(boundaryCollidedMask, collidedMask);
        Kokkos::deep_copy(collidedMask, tmp);  // need to deep_copy since bor returns a new view each time
        Kokkos::fence(); // ensure all operations are done before proceeding
    }
}

// TODO: document
void BoundaryManager::evaluateMobileBoundaryInteractions() {
    if (!hasMobileBCs_) return; // nothing to do if no motile BCs

    // TODO: if boundary motile, then update the boundary particles

    // TODO: Evaluate all BC-BC interactions through their boundary particles

    // TODO: integrate motile BCs (I think may need to repeat the above step
}
