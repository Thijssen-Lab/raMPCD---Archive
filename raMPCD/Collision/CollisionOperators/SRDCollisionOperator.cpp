#include "SRDCollisionOperator.h"

#include "Math/vector.h"

void SRDCollisionOperator::parseInitAbstract(const YAML::Node& config) {
    if (config["Alpha"]) {  // get alpha if it's set
        alpha = config["Alpha"].as<scal>();
    }

    // allocate views
    diff =dScal3View("SRD: Diff", ctx_->simParam.totalPop);
    randRot = dScalView("SRD: Rotation angles", ctx_->simParam.totalPop);
    randAxis = dScal3View("SRD: Random rotation axes", ctx_->simParam.numCells);

    // for 2D, set the axis to the z axis now (0, 0, 1)
    if (ctx_->simParam.dim == _2D) {
        Kokkos::parallel_for(
            "SRD: Set rotation axis to z-axis for 2D",
            Kokkos::RangePolicy<>(0, ctx_->simParam.numCells),
            KOKKOS_CLASS_LAMBDA(const int pIdx) {
                randAxis(pIdx, 0) = 0.0;
                randAxis(pIdx, 1) = 0.0;
                randAxis(pIdx, 2) = 1.0;
            }
        );
    }
}

void SRDCollisionOperator::resetState() {
    // reset all state vectors to zero
    Kokkos::deep_copy(diff, 0.0);
    Kokkos::deep_copy(randRot, 0.0);
    if (ctx_->simParam.dim == _3D) {
        Kokkos::deep_copy(randAxis, 0.0);  // only need to reset the axis in 3D (otherwise it's always (0, 0, 1))
    }
}

/*!
    @brief Evaluates the SRD collision operator.

    @details Computes the difference of each particle's velocity from the cell VCM, and rotates it about an arbitrary
    cartesian axis by \pm \alpha.
*/
void SRDCollisionOperator::evaluate(dScal3View particleUpdatedVelocities) {
    // get local copies of various things we need
    auto pVel = Cabana::slice<PMem::V>(ctx_->particleList);
    auto pCell = Cabana::slice<PMem::Cell>(ctx_->particleList);
    auto cVCM = Cabana::slice<CMem::VCM>(ctx_->cellList);
    const int dim = ctx_->simParam.dim;
    auto &randPool = ctx_->randPool;

    // first, compute the differences from VCM (\vel_i - \vcm_C)
    Kokkos::parallel_for(
        "SRD: Compute particle vel differences from VCM",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA (const int pIdx) {
            int cIdx = pCell(pIdx);
            for (int d = 0; d < dim; ++d) {
                diff(pIdx, d) = pVel(pIdx, d) - cVCM(cIdx, d);  // compute the difference from VCM
            }
        }
    );

    // Now, randomly generate the rotation angle
    Kokkos::parallel_for(
        "SRD: Generate random rotation angles",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA (const int pIdx) {
            auto gen = randPool.get_state();

            const scal sign = gen.drand(0.0, 1.0) < 0.5 ? -1 : 1;  // choose sign randomly
            randRot(pIdx) = sign * alpha;

            randPool.free_state(gen);
        }
    );

    // if in 3d, need to pick a random rotation axis
    if (ctx_->simParam.dim == _3D) {
        Kokkos::parallel_for(
            "SRD: Pick random rotation axes",
            Kokkos::RangePolicy<>(0, ctx_->simParam.numCells),
            KOKKOS_CLASS_LAMBDA (const int cIdx) {
                auto gen = randPool.get_state();

                int axisIdx = gen.urand(0, 2);  // pick a random axis (0, 1, or 2)
                randAxis(cIdx, axisIdx) = 1.0;  // reset has set axis all to zero, so just set 1 in the chosen axis

                randPool.free_state(gen);
            }
        );
    }

    // Now need to find the rotated velocity for each particle and then add it to their velocity
    Kokkos::parallel_for(
        "SRD: Compute rotated velocities and apply them",
        Kokkos::RangePolicy<>(0, ctx_->simParam.totalPop),
        KOKKOS_CLASS_LAMBDA (const int pIdx) {
            int cIdx = pCell(pIdx);  // get the cell index for the particle

            // need to get local scal3s of the difference vector and the rotation axis
            scal3 diffVec;
            scal3 randAxisVec;
            for (int d = 0; d < _3D; ++d) {  // needs to be _3D because of the rotation axis
                diffVec[d] = diff(pIdx, d);
                randAxisVec[d] = randAxis(cIdx, d);
            }

            scal3 rotatedVel;
            Math::Vec::rotate(diffVec, randAxisVec, randRot(pIdx), rotatedVel);  // rotate the difference vector

            // add the rotated velocity to the particle's velocity
            for (int d = 0; d < dim; ++d) {
                particleUpdatedVelocities(pIdx, d) += rotatedVel[d];
            }
        }
    );
}
