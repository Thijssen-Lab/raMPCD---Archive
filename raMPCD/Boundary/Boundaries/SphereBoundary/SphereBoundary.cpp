#include "SphereBoundary.h"

#include "Boundary/Boundaries/SphereBoundary/Kernels_Sphere.h"

/*!
    @brief Main collision checking function for the boundary.

    @details Checks if the given (masked) positions are colliding with the boundary (ie, are inside the surface).
    Particles that are found to be colliding will have their corresponding entry in the collidedMask set to true.

    @param pPos View of the particle positions to check for collisions - Size N
    @param mask LoopMask corresponding to the particles to check for collisions
    @param collidedMask View of the mask to set for particles that collided, same indices as pPos - Size N

    @note If using slices of the main particle AoSoA, use Cabana::copySliceToView to convert to a view for pPos.
*/
void SphereBoundary::checkAbstractCollisions(dScal3View pPos, LoopMask mask, dBoolView collidedMask) {
    Kernel_Sphere_CheckCollisions checkCollisionsKernel(Q, ctx_->simParam.dim, mask, pPos, collidedMask, radius_);

    Kokkos::parallel_for(
        "SphereBoundary: checkAbstractCollisions",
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
void SphereBoundary::computeAbstractCollisionProperties(LoopMask collidedMask, dScalView crossTimes,
    dScal3View collisionNormals, dScal3View collisionTangents) {
    auto pPos = Cabana::slice<PMem::Q>(ctx_->particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx_->particleList);

    Kernel_Sphere_ComputeCollisionProperties computePropertiesKernel(collidedMask, crossTimes, collisionNormals,
        collisionTangents,pPos, pVel, ctx_->simParam.dim, Q, radius_);
    Kokkos::parallel_for(
        "SphereBoundary: computeAbstractCollisionProperties",
        collidedMask.getRangePolicy(),
        computePropertiesKernel
    );
}

/// Parses and initialises the abstract boundary state variables from the provided YAML node
void SphereBoundary::parseInitAbstractBoundary(const YAML::Node& node) {
    // get radius from node
    if (!node["Radius"]) {
        throw std::runtime_error("No 'Radius' node provided for Sphere boundary "+boundaryIdentifier_);
    }
    radius_ = node["Radius"].as<scal>();
    if (radius_ <= 0.0) {
        throw std::runtime_error("Sphere boundary "+boundaryIdentifier_+" has invalid radius (<= 0).");
    }
}

/// Resets the abstract state variables of the boundary between timesteps
void SphereBoundary::resetAbstractState() {
    return;  // nothing to do here since this is a simple boundary
}
