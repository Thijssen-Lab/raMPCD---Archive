#ifndef KERNEL_APPLYBOUNDARYRULES_H
#define KERNEL_APPLYBOUNDARYRULES_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Math/calc.h"
#include "Math/vector.h"
#include "Boundary/BoundaryProperties.h"
#include "Utils/LoopMask/LoopMask.h"
#include "Utils/types.h"

/*!
    @brief Kernel for application of boundary rules to a set of particles detected to have collided with the boundary.

    @details To apply boundary rules, this kernel does the following to all particles that have collided:
    1. For each collided particle, "rewind" the particle back to the collision point using the cross time
    2. Using the boundary properties, compute the new particle properties by projecting them on the normal and tangent
       directions, applying the multipliers, then recombining them
    3. "Forward wind" the particle to the end of the timestep using the cross time
*/
template <class TPosSlice, class TVelSlice>
struct Kernel_ApplyBoundaryRules {
    Kernel_ApplyBoundaryRules(TPosSlice pos, TVelSlice vel, LoopMask collidedParticleMask,
                              BoundaryProperties boundaryProps, dScalView crossTimes, dScal3View boundaryNormals,
                              dScal3View boundaryTangents, int dim) :
        pPos(pos), pVel(vel), collidedParticleMask(collidedParticleMask),
        boundaryProps(boundaryProps), crossTimes(crossTimes),
        boundaryNormals(boundaryNormals), boundaryTangents(boundaryTangents), dim(dim) {}

    // Particle properties
    TPosSlice pPos;  //< Slice of particle positions
    TVelSlice pVel;  //< Slice of particle velocities
    LoopMask collidedParticleMask;  ///< Loop mask of particles that collided with the boundary

    // Boundary properties
    BoundaryProperties boundaryProps;
    dScalView crossTimes;  ///< View of the collision cross times (in simulation
    dScal3View boundaryNormals;  ///< View of the boundary normals at the collision points
    dScal3View boundaryTangents;  ///< View of the boundary tangents at the collision points

    // Misc properties
    int dim;  ///< Dimensionality of the system

    KOKKOS_INLINE_FUNCTION
    void operator()(const int maskedIdx) const {
        int globalIdx = collidedParticleMask.getGlobalID(maskedIdx);

        // get local copies of the properties we need
        const scal crossTime = crossTimes(globalIdx);  // in simulation time units
        const scal3 nSurf = {boundaryNormals(globalIdx, 0), boundaryNormals(globalIdx, 1), boundaryNormals(globalIdx, 2)};
        const scal3 tSurf = {boundaryTangents(globalIdx, 0), boundaryTangents(globalIdx, 1), boundaryTangents(globalIdx, 2)};

        // "rewind" the particle back to the collision point using an eulerian integrator
        for (int d = 0; d < dim; ++d) {
            pPos(globalIdx, d) = Math::Calc::integrate_e(
                pPos(globalIdx, d),
                pVel(globalIdx, d),
                -crossTime  // using negative cross time to rewind
            );
        }

        // particle is now at the collision point. Now, apply the collision rules one by one

        // Particle velocity:
        const scal3 vBefore = {pVel(globalIdx, 0), pVel(globalIdx, 1), pVel(globalIdx, 2)};
        scal vN = Math::Vec::dotprod(vBefore, nSurf);  // normal component of velocity
        scal vT = Math::Vec::dotprod(vBefore, tSurf);  // tangential component of velocity
        // apply the multipliers
        vN *= boundaryProps.MVN;
        vT *= boundaryProps.MVT;
        // apply the adders
        vN += boundaryProps.AVN;
        vT += boundaryProps.AVT;
        // recombine to get the new velocity
        for (int d = 0; d < dim; ++d) {
            pVel(globalIdx, d) = vN * nSurf[d] + vT * tSurf[d];
        }

        // Finally, "forward wind" the particle to the end of the timestep using the new properties
        for (int d = 0; d < dim; ++d) {
            pPos(globalIdx, d) = Math::Calc::integrate_e(
                pPos(globalIdx, d),
                pVel(globalIdx, d),
                crossTime  // using positive cross time to forward wind
            );
        }
    }
};

#endif //KERNEL_APPLYBOUNDARYRULES_H
