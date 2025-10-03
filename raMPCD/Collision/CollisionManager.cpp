#include "CollisionManager.h"

#include <Math/bool.h>
#include <Math/vector.h>

#include "Utils/Factories/TypeFactory.h"

/*!
    @brief Prepares the collision manager by reading the configuration and initialising the collision operators.

    @param collisionConfig The YAML node containing the collision configuration. ie, everything inside the "Collision"
   section of the config file
*/
void CollisionManager::prepareCollisionManager(const YAML::Node& collisionConfig) {
    // iterate over the collision configuration and create and prepare the collision operators
    for (const auto& operatorNode : collisionConfig) {
        if (!operatorNode["Name"]) {
            throw std::runtime_error("Collision operator configuration does not contain 'Name' field.");
        }
        std::string operatorName = operatorNode["Name"].as<std::string>();

        Logger::Log().logLine(LogLevel::Debug,
            "CollisionManager: prepareCollisionManager: Preparing operator name: " + operatorName
        );

        // instantiate the operator and init it with the context and configuration
        auto operatorPtr = TypeFactory<AbstractCollisionOperator>::instance().create(operatorName);
        operatorPtr->initialise(&ctx_, operatorNode);
        // get the operator properties and merge them to the sim context
        auto operatorDependencies = operatorPtr->getRequiredProperties();
        ctx_.simParam.requiredProperties.merge(operatorDependencies);
        collisionStack_.push_back(std::move(operatorPtr));  // add to the stack
    }

    // set internal state
    pUpdatedVel_ = dScal3View("CollisionManager: UpdatedParticleVelocities", ctx_.simParam.totalPop);
    Kokkos::deep_copy(pUpdatedVel_, 0.0); // initialise to zero

    isInitialised_ = true;
}

/*!
    @brief Evaluates the collision stack for the current timestep.
*/
void CollisionManager::evaluateCollisionStack() {
    ensureInitialised();

    Logger::Log().logLine(LogLevel::Debug, "CollisionManager: Evaluating collision stack");

    Kokkos::deep_copy(pUpdatedVel_, 0.0);  // Reset update velocities view

    // now iterate over the collision stack and evaluate each one
    for (const auto& operatorPtr : collisionStack_) {
        if (Logger::Log().shouldLog(LogLevel::Debug)) {
            Logger::Log().logLine(LogLevel::Debug,
                "CollisionManager: evaluateCollisionStack: Evaluating operator '" + operatorPtr->getName() + "'"
            );
        }

        operatorPtr->resetState();  // reset the operator state for new timestep
        operatorPtr->evaluate(pUpdatedVel_);  // evaluate the operator
    }

    #ifdef DEBUG_BUILD
    checkMomentumConservation(ctx_, pUpdatedVel_);  // check momentum conservation if in debug build
    #endif  // DEBUG_BUILD

    // At end, add the new vcms to the particle velocities and copy them to the particle
    auto pVel = Cabana::slice<PMem::V>(ctx_.particleList);
    auto pCell = Cabana::slice<PMem::Cell>(ctx_.particleList);
    auto cVcm = Cabana::slice<CMem::VCM>(ctx_.cellList);
    const int dim = ctx_.simParam.dim;
    auto localUpdatedVel = pUpdatedVel_;  // local copy of updated velocities
    Kokkos::parallel_for(
        "CollisionManager: evaluateCollisionStack: Set particle velocities",
        Kokkos::RangePolicy<>(0, ctx_.simParam.totalPop),
        KOKKOS_LAMBDA(const int pIdx) {
            int cIdx = pCell(pIdx);  // get cell id corresponding to particle

            for (int d = 0; d < dim; ++d) {
                pVel(pIdx, d) = cVcm(cIdx, d) + localUpdatedVel(pIdx, d);
            }
        }
    );
}

/*!
    @brief Checks to ensure the collision manager is initialised, throwing a runtime error if not
*/
inline void CollisionManager::ensureInitialised() const {
    if (!isInitialised_) {
        throw std::runtime_error("CollisionManager: Collision manager is not initialised.");
    }
}

/*!
    @brief Verifies that momentum is conserved within each cell after collisions.

    @details One of the fundamental "axioms" for MPCD collision operators is that they must conserve momentum within
    each cell. This function checks this by accumulating the total momentum change in each cell through the pUpdatedVel_
    member. If any cell has a non-zero total momentum change, it logs a warning. This is seperate from the collision
    manager class to avoid private class member errors on cuda builds.

    @note This function will only launch if the code is compiled in a debug configuration.
*/
void checkMomentumConservation(SimContext<> ctx_, dScal3View pUpdatedVel_) {
    Logger::Log().logLine(LogLevel::Debug, "CollisionManager: Checking momentum conservation");

    // prepare container for cell updated momenta and corresponding scatterview
    dScal3View cUpdatedMomentum("CollisionManager: CheckMomentumConservation: CellUpdatedMomentum", ctx_.simParam.numCells);
    auto cUpdatedMomentumScatter = Kokkos::Experimental::create_scatter_view(cUpdatedMomentum);

    // prepare local copies
    auto localUpdatedVel = pUpdatedVel_;  // local copy of updated velocities
    auto pCell = Cabana::slice<PMem::Cell>(ctx_.particleList);
    auto pSpec = Cabana::slice<PMem::Spec>(ctx_.particleList);
    auto specView = ctx_.speciesList;
    const int dim = ctx_.simParam.dim;
    Kokkos::parallel_for(
        "CollisionManager: checkMomentumConservation: Accumulating cell momentum changes",
        Kokkos::RangePolicy<>(0, ctx_.simParam.totalPop),
        KOKKOS_LAMBDA (const int pIdx) {
            int cIdx = pCell(pIdx);  // get cell id corresponding to particle

            // get mass
            int specIdx = pSpec(pIdx);
            scal mass = specView(specIdx).mass;

            // accumulate momentum change
            auto access = cUpdatedMomentumScatter.access();
            for (int d = 0; d < dim; ++d) {
                access(cIdx, d) += mass * localUpdatedVel(pIdx, d); // accumulate the velocity change
            }
        }
    );
    Kokkos::Experimental::contribute(cUpdatedMomentum, cUpdatedMomentumScatter);  // accumulate the scatter view
    Kokkos::fence();

    // Now normalise each to get |\sum_i m_i \Xi_i| for each cell, and denote if non-zero
    dScalView cUpdatedMomentumNorm("CollisionManager: CheckMomentumConservation: CellUpdatedMomentumNorm", ctx_.simParam.numCells);
    dBoolView cNonZeroMomentumChange("CollisionManager: CheckMomentumConservation: CellNonZeroMomentumChange", ctx_.simParam.numCells);
    Kokkos::parallel_for(
        "CollisionManager: checkMomentumConservation: Normalising cell momentum changes",
        Kokkos::RangePolicy<>(0, ctx_.simParam.numCells),
        KOKKOS_LAMBDA (const int cIdx) {
            scal3 momentumChange;
            for (int d = 0; d < dim; ++d) momentumChange[d] = cUpdatedMomentum(cIdx, d);

            cUpdatedMomentumNorm(cIdx) =  Math::Vec::norm(momentumChange);
            cNonZeroMomentumChange(cIdx) = !Math::Calc::feq(cUpdatedMomentumNorm(cIdx), 0.0);
        }
    );

    // Finally, check which cells have non-zero momentum change, logging appropriately if so
    int nNonZeroCells = Math::Bool::countTrue(cNonZeroMomentumChange);
    if (nNonZeroCells > 0) {
        Logger::Log().logLine(LogLevel::Critical,
            "Found " + std::to_string(nNonZeroCells) + " cells with non-zero momentum change after collisions!"
        );
    }
}
