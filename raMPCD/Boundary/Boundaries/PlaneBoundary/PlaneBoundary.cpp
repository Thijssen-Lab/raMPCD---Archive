#include "PlaneBoundary.h"

#include "Math/vector.h"
#include "Boundary/Boundaries/PlaneBoundary/Kernels_Plane.h"

/*!
    @brief Main collision checking function for the boundary.

    @details Checks if the given (masked) positions are colliding with the boundary (ie, are inside the surface).
    Particles that are found to be colliding will have their corresponding entry in the collidedMask set to true.

    @param pPos View of the particle positions to check for collisions - Size N
    @param mask LoopMask corresponding to the particles to check for collisions
    @param collidedMask View of the mask to set for particles that collided, same indices as pPos - Size N

    @note If using slices of the main particle AoSoA, use Cabana::copySliceToView to convert to a view for pPos.
    @warning Cabana::copySliceToView has issues with CUDA release builds, so consider using the copySlice2ToView() wrapper
*/
void PlaneBoundary::checkAbstractCollisions(dScal3View pPos, LoopMask mask, dBoolView collidedMask) {
    Kernel_Plane_CheckCollisions checkCollisionsKernel(Q, ctx_->simParam.dim, mask, pPos, collidedMask,
        planeNormal_);

    Kokkos::parallel_for(
        "PlaneBoundary: checkAbstractCollisions",
        mask.getRangePolicy(),
        checkCollisionsKernel
    );
}

/*!
    @brief Computes the properties of colliding particles at the point of collision with the surface.

    @details This function is called after the main collision check, and uses the main context to compute the
    properties relating to the collision of each particle with the surface. Specifically, it computes:
    - The cross time in simulation time units, which is the time needed to rewind the particle to the boundary
    surface
    - The surface normal and tangent at the collision point

    @param collidedMask LoopMask corresponding to the particles that have collided
    @param crossTimes View to write the computed cross times (in simulation units, not timestep fraction)
    corresponding to each collided particle - Size N
    @param collisionNormals View to write the computed surface normals at the collision point for each collided
    particle - Size N, MUST BE UNIT VECTORS
    @param collisionTangents View to write the computed surface tangents at the collision point for each collided
    particle - Size N, MUST BE UNIT VECTORS

    @note crossTimes, collisionNormals, and collisionTangents have size equal to the total number of particles in
    the system. From the collided mask, get the actual indices of the collided particles (in the context), and for
    each of those, write the computed values to the corresponding global index in the views.
*/
void PlaneBoundary::computeAbstractCollisionProperties(LoopMask collidedMask, dScalView crossTimes,
    dScal3View collisionNormals, dScal3View collisionTangents) {
    auto pPos = Cabana::slice<PMem::Q>(ctx_->particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx_->particleList);

    Kernel_Plane_ComputeCollisionProperties computePropertiesKernel(collidedMask, crossTimes, collisionNormals,
        collisionTangents,pPos, pVel, ctx_->simParam.dim, Q, planeNormal_, planeTangent_);

    Kokkos::parallel_for(
        "PlaneBoundary: computeAbstractCollisionProperties",
        collidedMask.getRangePolicy(),
        computePropertiesKernel
    );
}

/// Parses and initialises the abstract boundary state variables from the provided YAML node
void PlaneBoundary::parseInitAbstractBoundary(const YAML::Node& node) {
    // get plane normal from node
    if (!node["Normal"]) {
        throw std::runtime_error("No 'Normal' node provided for Plane boundary "+boundaryIdentifier_);
    }
    if (node["Normal"].size() < ctx_->simParam.dim) {
        throw std::runtime_error("'Normal' node for Plane boundary "+boundaryIdentifier_+" has incorrect dimensions. Must be at least the size of the simulation dimension.");
    }
    for (size_t d = 0; d < ctx_->simParam.dim; ++d) {
        planeNormal_[d] = node["Normal"][d].as<scal>();
    }

    // prepare the plane normal
    scal norm = Math::Vec::norm(planeNormal_);
    if (Math::Calc::feq(norm, 0.0)) {
        throw std::runtime_error("Plane boundary "+boundaryIdentifier_+" has zero-length normal vector.");
    }
    Math::Vec::normalise(planeNormal_, planeNormal_);
    // compute a tangent vector (arbitrarily chosen)
    if (ctx_->simParam.dim == 2) {
        planeTangent_[0] = -planeNormal_[1];
        planeTangent_[1] = planeNormal_[0];
        planeTangent_[2] = 0.0;
    } else if (ctx_->simParam.dim == 3) {
        // use cross product with an arbitrary vector (not parallel to normal)
        scal3 arbitrary = {1.0, 0.0, 0.0};
        if (Math::Calc::feq(std::abs(Math::Vec::dotprod(planeNormal_, arbitrary)), 1.0)) {
            arbitrary[0] = 0.0; arbitrary[1] = 1.0; arbitrary[2] = 0.0; // change arbitrary vector if parallel
        }
        Math::Vec::crossprod(planeNormal_, arbitrary, planeTangent_);
        Math::Vec::normalise(planeTangent_, planeTangent_);
    }
}

/// Resets the abstract state variables of the boundary between timesteps
void PlaneBoundary::resetAbstractState() {
    return;  // nothing to do here since this is a simple boundary
}
