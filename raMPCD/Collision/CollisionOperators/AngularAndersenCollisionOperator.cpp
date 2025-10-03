#include "AngularAndersenCollisionOperator.h"

#include <Math/vector.h>

Registrar<AbstractCollisionOperator, AngularAndersenCollisionOperator> AngularAndersenCollisionOperator::reg("AngularAndersen");

void AngularAndersenCollisionOperator::parseInitAbstract(const YAML::Node& config) {
    AndersenCollisionOperator::parseInitAbstract(config);  // do base class

    particleRelPositions_ = dScal3View("AngularAndersen: Particle relative positions", ctx_->simParam.totalPop);
    cellAngularMomentumBuffer_ = dScal3View("AngularAndersen: Cell angular momenta", ctx_->simParam.numCells);
    cellAngularBuffer_ = dScal3View("AngularAndersen: Cell angular corrections", ctx_->simParam.numCells);
}

void AngularAndersenCollisionOperator::resetState() {
    AndersenCollisionOperator::resetState();  // do base class

    Kokkos::deep_copy(particleRelPositions_, 0.0);
    Kokkos::deep_copy(cellAngularMomentumBuffer_, 0.0);
    Kokkos::deep_copy(cellAngularBuffer_, 0.0);
}

/*!
    @brief Evaluates the angular conerving Andersen operator

    @details After evaluating the base Andersen operator, this then computes the angular conserving term. That is, for
    each particle, it computes (\tens{I}_C \cdot \delta \mathcal{L}_C) \times \vec{r}_i, where
    \mathcal{L}_C = \sum_C m_i (v_i - \xi_i) \times (r_i - r_{COM, C}).
    It does so by first finding the angular velocity term for each cell (\mathcal{L}_C). It then multiplies this by the
    inverse of the inertia tensor for each cell, before finally crossing this with the relative position of each
    particle and applying it to the particle velocity.
*/
void AngularAndersenCollisionOperator::evaluate(dScal3View particleUpdatedVelocities) {
    AndersenCollisionOperator::evaluate(particleUpdatedVelocities);  // do base class
    // at this point, we've computed the MB velocities for each particle, found the residuals, and applied them to the
    // particleUpdatedVelocities view.
    // remainder of this function computes the (\tens{I}_C \cdot \delta \mathcal{L}_C) \times \vec{r}_i term in parts.

    // Get local copies of things we need
    const int dim = ctx_->simParam.dim;
    auto pCell = Cabana::slice<PMem::Cell>(ctx_->particleList);
    auto pPos = Cabana::slice<PMem::Q>(ctx_->particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx_->particleList);
    auto pSpec = Cabana::slice<PMem::Spec>(ctx_->particleList);
    auto cInertia = Cabana::slice<CMem::I>(ctx_->cellList);
    auto cPop = Cabana::slice<CMem::Pop>(ctx_->cellList);
    auto cCOM = Cabana::slice<CMem::COM>(ctx_->cellList);

    // find the angular velocity term for each cell
    auto specList = ctx_->speciesList;  // local species list needed for masses
    Kokkos::parallel_for(
        "AngularAndersen: Find cellular angular momentum",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA(const int pIdx) {
            int cIdx = pCell(pIdx);
            scal mass = specList(pSpec(pIdx)).mass;

            // get relative position and diff in velocity
            scal relPos[3] = {0.0, 0.0, 0.0};  // diff from COM
            scal velDiff[3] = {0.0, 0.0, 0.0};  // weighted difference from velocity to generated velocity
            for (int d = 0; d < dim; ++d) {
                relPos[d] = pPos(pIdx, d) - cCOM(cIdx, d);
                velDiff[d] = mass * (pVel(pIdx, d) - generatedVelocities_(pIdx, d));

                // store rel pos in buffer for later
                particleRelPositions_(pIdx, d) = relPos[d];
            }

            // compute cross product
            scal3 angularContribution = {0.0, 0.0, 0.0};
            Math::Vec::crossprod(relPos, velDiff, angularContribution);
            // atomic add to cell buffer
            for (int d = 0; d < _3D; ++d) {
                Kokkos::atomic_add(&cellAngularMomentumBuffer_(cIdx, d), angularContribution[d]);
            }
        }
    );

    // invert the inertia tensor for each cell and compute angular term (ie, \omega = I^-1 * L)
    Kokkos::parallel_for(
        "AngularAndersen: Compute angular term for each cell",
        Kokkos::RangePolicy<>(0, ctx_->simParam.numCells),
        KOKKOS_CLASS_LAMBDA(const int cIdx) {
            scal invertInertia[3][3] = {0.0};
            if (dim == _3D) {  // In 3D, need full inversion
                // if 2 or less particles, then I is singular and cannot be inverted. keep inertia at zero so final
                // computation zero's out
                if (cPop(cIdx) >= 3) {
                    // otherwise, do inversion
                    scal inertiaMat[3][3];
                    for (int dx = 0; dx < _3D; ++dx) for (int dy = 0; dy < _3D; ++dy) {  // copy out to local
                        inertiaMat[dx][dy] = cInertia(cIdx, dx, dy);
                    }
                    Math::Vec::matInv3(inertiaMat, invertInertia);
                }
            } else if (dim == _2D) {
                // In 2D, only need Izz component
                invertInertia[2][2] = Math::Calc::safeDiv(1.0, cInertia(cIdx, 2, 2));
            }

            // now compute the angular velocity correction
            scal3 cellAngularMomentum = {0.0, 0.0, 0.0};
            for (int d = 0; d < _3D; ++d) {
                cellAngularMomentum[d] = cellAngularMomentumBuffer_(cIdx, d);
            }
            scal3 angTerm = {0.0, 0.0, 0.0};
            Math::Vec::matMultVec(invertInertia, cellAngularMomentum, angTerm);
            // store in buffer
            for (int d = 0; d < _3D; ++d) {
                cellAngularBuffer_(cIdx, d) = angTerm[d];
            }
        }
    );

    // finally, for each particle do the cross prod with the relative position and add to the particle velocity
    Kokkos::parallel_for(
        "AngularAndersen: Apply angular velocity to particles",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA(const int pIdx) {
            int cIdx = pCell(pIdx);

            scal3 particleRelPos = {0.0, 0.0, 0.0};
            scal3 cellAngular = {0.0, 0.0, 0.0};
            for (int d = 0; d < _3D; ++d) {  // copy from buffers
                particleRelPos[d] = particleRelPositions_(pIdx, d);
                cellAngular[d] = cellAngularBuffer_(cIdx, d);
            }
            scal3 particleAngularTerm = {0.0, 0.0, 0.0};
            Math::Vec::crossprod(cellAngular, particleRelPos, particleAngularTerm);

            // Finally, append to the particle updated velocity
            for (int d = 0; d < dim; ++d) {
                particleUpdatedVelocities(pIdx, d) += particleAngularTerm[d];
            }
        }
    );
}
