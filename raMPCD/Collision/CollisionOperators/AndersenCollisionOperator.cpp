#include "AndersenCollisionOperator.h"

#include "Math/rand.h"
#include "Utils/defines.h"

Registrar<AbstractCollisionOperator, AndersenCollisionOperator> AndersenCollisionOperator::reg("Andersen");

void AndersenCollisionOperator::parseInitAbstract(const YAML::Node& config) {
    // Allocate views
    generatedVelocities_ = dScal3View("Andersen: Generated velocities", ctx_->simParam.totalPop);
    cellResidualVelocityBuffer_ = dScal3View("Andersen: Cell residual velocities", ctx_->simParam.numCells);
}

void AndersenCollisionOperator::resetState() {
    Kokkos::deep_copy(generatedVelocities_, 0.0);
    Kokkos::deep_copy(cellResidualVelocityBuffer_, 0.0);
}

/*!
    @brief Evaluates the Andersen collision operator.

    @details Generates random MB velocities for each particle, buffering them for each cell. Then, computes the residual
    velocity of each cell using the buffered velocities, and applies the generated velocities and subtracting the cell
    residual.
*/
void AndersenCollisionOperator::evaluate(dScal3View particleUpdatedVelocities) {
    // Get local copies of various things we need
    auto pSpec = Cabana::slice<PMem::Spec>(ctx_->particleList);
    auto pCell = Cabana::slice<PMem::Cell>(ctx_->particleList);
    auto cM = Cabana::slice<CMem::M>(ctx_->cellList);
    auto specView = ctx_->speciesList;  // local species list needed for masses
    auto &randPool = ctx_->randPool;
    const int dim = ctx_->simParam.dim;  // get the dimension of the simulation

    // generate random velocities for each particle
    Kokkos::parallel_for(
        "Andersen: Generate random velocities",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA(const int pIdx) {
            auto gen = randPool.get_state();

            const int cIdx = pCell(pIdx);
            const int sIdx = pSpec(pIdx);
            const scal mass = specView(sIdx).mass;  // get the mass of the particle
            for (int d = 0; d < dim; ++d) {
                const scal velComponent = Math::Rand::genMB(gen, KBT, mass);  // generate a random velocity component
                generatedVelocities_(pIdx, d) = velComponent;
                Kokkos::atomic_add(&cellResidualVelocityBuffer_(cIdx, d), mass * velComponent);  // atomic since multiple particles can access at once
            }

            randPool.free_state(gen);
        }
    );
    Kokkos::fence();

    // Apply the generated velocities to the particleUpdatedVelocities view
    Kokkos::parallel_for(
        "Andersen: Apply generated velocities",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA(const int pIdx) {
            const int cIdx = pCell(pIdx);
            const scal cMass = cM(cIdx);

            for (int d = 0; d < dim; ++d) {
                const scal collisionVelocity = generatedVelocities_(pIdx, d) - cellResidualVelocityBuffer_(cIdx, d) / cMass;
                particleUpdatedVelocities(pIdx, d) = collisionVelocity;
            }
        }
    );
}


