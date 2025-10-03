#ifndef KERNELS_SPHERE_H
#define KERNELS_SPHERE_H
#include <Math/vector.h>

/// @brief Kernel for computing collision checks against a spherical boundary.
struct Kernel_Sphere_CheckCollisions {
    Kernel_Sphere_CheckCollisions(const scal3 Q, const int dim, const LoopMask mask, const dScal3View pPos,
        dBoolView collidedMask, const scal radius) :
    dim_(dim), mask_(mask), pPos_(pPos), collidedMask_(collidedMask), radius_(radius) {
        for (int d = 0; d < dim; ++d) {
            Q_[d] = Q[d];
        }
    }

    int dim_;
    LoopMask mask_;
    dScal3View pPos_;
    dBoolView collidedMask_;
    scal3 Q_;
    scal radius_;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int maskedIdx) const {
        int globalIdx = mask_.getGlobalID(maskedIdx);

        scal dist2 = 0.0;  // will contain |r_i - Q_b|^2
        for (int d = 0; d < dim_; ++d) {
            scal relPos = pPos_(globalIdx, d) - Q_[d];
            dist2 += relPos * relPos;
        }
        collidedMask_[globalIdx] = (dist2 <= radius_ * radius_);  // simple bounds check
    }
};

/*!
    @brief Kernel for computing collision properties against a spherical boundary.

    @details Given your particle i at position x_i with velocity v_i, and a sphere boundary with center Q_b and radius
    R, compute the time \tau to the intersection with the boundary and compute surface properties.
*/
template <class TPosSlice, class TVelSlice>
struct Kernel_Sphere_ComputeCollisionProperties {
    Kernel_Sphere_ComputeCollisionProperties(LoopMask collidedMask, dScalView crossTimes, dScal3View collisionNormals,
        dScal3View collisionTangents, TPosSlice pPos, TVelSlice pVel, const int dim, const scal3 Q,
        const scal radius) :
    collidedMask_(collidedMask), crossTimes_(crossTimes), collisionNormals_(collisionNormals),
    collisionTangents_(collisionTangents), pPos_(pPos), pVel_(pVel), dim_(dim), radius_(radius) {
        for (int d = 0; d < dim; ++d) {
            Q_[d] = Q[d];
        }
    }

    LoopMask collidedMask_;
    dScalView crossTimes_;
    dScal3View collisionNormals_;
    dScal3View collisionTangents_;
    TPosSlice pPos_;
    TVelSlice pVel_;
    int dim_;
    scal3 Q_;
    scal radius_;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int maskedIdx) const {
        int globalIdx = collidedMask_.getGlobalID(maskedIdx);

        // Find cross time
        /*
            Goal: want to find the time \tau such that |(x_i - \tau v_i) - Q_b| = R
            Expanding gives a quadratic equation in \tau:
            |v_i|^2 \tau^2 - 2 (dx . v_i) \tau + (|dx|^2 - R^2) = 0 where dx = x_i - Q_b
            Solve using the quadratic formula. Note that we want the smallest positive root.
        */
        scal3 dx; // will contain x_i - Q_b
        scal3 pv; // will contain v_i
        for (int d = 0; d < dim_; ++d) {
            dx[d] = pPos_(globalIdx, d) - Q_[d];
            pv[d] = pVel_(globalIdx, d);
        }
        // get coefficients
        scal a = Math::Vec::dotprod(pv, pv);
        scal b = -2.0 * Math::Vec::dotprod(dx, pv);
        scal c = Math::Vec::dotprod(dx, dx) - radius_ * radius_;
        // compute discriminant
        scal disc = b * b - 4.0 * a * c;
        if (disc < 0.0) {
            // no real roots - should never happen if this is called correctly, but set to -1 to indicate error
            crossTimes_(globalIdx) = -1.0;
            return;
        }
        // Now compute the root (only taking the positive root, since the negative one corresponds to the "exit" time)
        scal sqrtDisc = Kokkos::sqrt(disc);
        scal tau = (-b + sqrtDisc) / (2.0 * a);
        crossTimes_(globalIdx) = tau;

        // Now we know the collision point, so can use this to compute the normal and tangent
        scal3 collisionPoint;
        for (int d = 0; d < dim_; ++d) {
            collisionPoint[d] = pPos_(globalIdx, d) - tau * pVel_(globalIdx, d);
        }
        // normal is (collisionPoint - Q_b) normalized
        scal3 normal;
        for (int d = 0; d < dim_; ++d) {
            normal[d] = collisionPoint[d] - Q_[d];
        }
        Math::Vec::normalise(normal, normal);
        // compute a tangent vector
        scal3 tangent = {0.0, 0.0, 0.0};
        if (dim_ == 2) {
            // trivial case
            tangent[0] = -normal[1];
            tangent[1] = normal[0];
        } else if (dim_ == 3) {
            // use cross product with an arbitrary vector (not parallel to normal)
            scal3 arbitrary = {1.0, 0.0, 0.0};
            if (Math::Calc::feq(std::abs(Math::Vec::dotprod(normal, arbitrary)), 1.0)) {
                arbitrary[0] = 0.0; arbitrary[1] = 1.0; arbitrary[2] = 0.0; // change arbitrary vector if parallel
            }
            Math::Vec::crossprod(normal, arbitrary, tangent);
            Math::Vec::normalise(tangent, tangent);
        }
        // set the normal and tangent in the views
        for (int d = 0; d < dim_; ++d) {
            collisionNormals_(globalIdx, d) = normal[d];
            collisionTangents_(globalIdx, d) = tangent[d];
        }
    }
};

#endif //KERNELS_SPHERE_H
