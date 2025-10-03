#ifndef KERNELS_PLANE_H
#define KERNELS_PLANE_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Math/vector.h"
#include "Utils/types.h"
#include "Utils/LoopMask/LoopMask.h"

/*!
    @brief Kernel for computing collision checks against a plane boundary.
*/
struct Kernel_Plane_CheckCollisions {
    Kernel_Plane_CheckCollisions(
        const scal3 Q, const int dim, const LoopMask mask, const dScal3View pPos, dBoolView collidedMask,
        const scal3 planeNormal) :
    dim_(dim), mask_(mask), pPos_(pPos), collidedMask_(collidedMask) {
        for (int d = 0; d < dim; ++d) {
            Q_[d] = Q[d];
            planeNormal_[d] = planeNormal[d];
        }
    }

    int dim_;
    LoopMask mask_;
    dScal3View pPos_;
    dBoolView collidedMask_;
    scal3 Q_ = {0.0, 0.0, 0.0};
    scal3 planeNormal_ = {0.0, 0.0, 0.0};

    KOKKOS_INLINE_FUNCTION
    void operator()(const int maskedIdx) const {
        int globalIdx = mask_.getGlobalID(maskedIdx);

        scal3 relPos;  // will contain r_i - Q_b
        for (int d = 0; d < dim_; ++d) {
            relPos[d] = pPos_(globalIdx, d) - Q_[d];
        }
        scal dotProd = Math::Vec::dotprod(relPos, planeNormal_);  // <= 0 if inside the plane
        collidedMask_[globalIdx] = (dotProd <= 0);
    }
};

/*!
    @brief Kernel for computing collision properties against a plane boundary.
*/
template <class TPosSlice, class TVelSlice>
struct Kernel_Plane_ComputeCollisionProperties {
    Kernel_Plane_ComputeCollisionProperties(LoopMask mask, dScalView crossTimes, dScal3View collisionNormals,
        dScal3View collisionTangents, TPosSlice pPos, TVelSlice pVel, const int dim, const scal3 Q,
        const scal3 planeNormal, const scal3 planeTangent) :
    collidedMask_(mask), crossTimes_(crossTimes), collisionNormals_(collisionNormals),
    collisionTangents_(collisionTangents), pPos_(pPos), pVel_(pVel), dim_(dim) {
        for (int d = 0; d < dim; ++d) {
            Q_[d] = Q[d];
            planeNormal_[d] = planeNormal[d];
            planeTangent_[d] = planeTangent[d];
        }
    }

    LoopMask collidedMask_;
    dScalView crossTimes_;
    dScal3View collisionNormals_;
    dScal3View collisionTangents_;
    TPosSlice pPos_;
    TVelSlice pVel_;
    int dim_;
    scal3 Q_ = {0.0, 0.0, 0.0};
    scal3 planeNormal_ = {0.0, 0.0, 0.0};
    scal3 planeTangent_ = {0.0, 0.0, 0.0};

    KOKKOS_INLINE_FUNCTION
    void operator()(const int maskedIdx) const {
        int globalIdx = collidedMask_.getGlobalID(maskedIdx);

        // for a plane, normal and tangent are trivial, so just set them
        for (int d = 0; d < dim_; ++d) {
            collisionNormals_(globalIdx, d) = planeNormal_[d];
            collisionTangents_(globalIdx, d) = planeTangent_[d];
        }

        // Now compute the cross time for this particle
        scal3 relPos;  // will contain r_i - Q_b
        for (int d = 0; d < dim_; ++d) {
            relPos[d] = pPos_(globalIdx, d) - Q_[d];
        }
        // compute how far inside the plane the particle is
        scal penetrationDepth = Math::Vec::dotprod(relPos, planeNormal_);  //  will be negative
        // cross time will be penetration depth divided by the normal component of the velocity
        scal vN = Math::Vec::dotprod(
            {pVel_(globalIdx, 0), pVel_(globalIdx, 1), pVel_(globalIdx, 2)},
            planeNormal_
        );  // normal component of velocity. should also be negative, but not necessarily...
        if (Math::Calc::feq(vN, 0.0)) {  // safety check
            // particle is moving parallel to the plane, so cannot compute a cross time
            crossTimes_(globalIdx) = 0.0;  // set to zero for safety
        } else {
            crossTimes_(globalIdx) = penetrationDepth / vN;  // in simulation time units
        }
    }

};

#endif //KERNELS_PLANE_H
