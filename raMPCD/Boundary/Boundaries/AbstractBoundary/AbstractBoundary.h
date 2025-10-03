#ifndef ABSTRACTBOUNDARY_H
#define ABSTRACTBOUNDARY_H

#include <string>

#include <yaml-cpp/yaml.h>

#include "Core/Context/SimContext.h"
#include "Boundary/BoundaryProperties.h"
#include "Core/GridHandler/Types/CellCorner.h"
#include "Utils/LoopMask/LoopMask.h"

/*!
    @brief Main interface for all boundary types.

    @details This abstrace base class is the main interface for all boundary types. It provides the common state vectors
    used by the boundaries, as well as the public interface functions called by the BoundaryManager. It also handles
    functionality common to all boundaries, such as managing the cell neighbour list, and application of boundary rules.
*/
class AbstractBoundary {
public:
    AbstractBoundary() = default;
    virtual ~AbstractBoundary() = default;  ///< (optional) virtual destructor

    // Public interface functions
    void initialise(SimContext<>* ctx, const YAML::Node& node, CellCornerList cellCorners, const size_t boundaryNumber);
    void allocateState();
    void resetState();
    void checkParticleCollisions();
    void tryApplyPhantomParticles();

    // Public getters
    /// @return Whether the boundary is motile
    bool isMotile() const { return boundaryProps_.mobile; }

    // Main abstract interface functions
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
    virtual void checkAbstractCollisions(dScal3View pPos, LoopMask mask, dBoolView collidedMask) = 0;

protected:  // state shared with derived members
    SimContext<>* ctx_;  ///< Pointer to the main simulation context
    BoundaryProperties boundaryProps_;  ///< Device view of the boundary properties
    std::string boundaryIdentifier_;  ///< Unique string ID of the boundary (name + integer ID) for logging

    // Dynamical properties (eg, core boundary state)
    scal3 Q = {0.0, 0.0, 0.0};  ///< The boundary's center of mass position
    scal3 V = {0.0, 0.0, 0.0};  ///< The boundary's translational velocity
    scal3 dV = {0.0, 0.0, 0.0};  ///< The change in boundary velocity this timestep
    scal3 U = {1.0, 0.0, 0.0};  ///< The boundary's orientation (as a unit vector indicating the "up" direction)
    scal3 W = {0.0, 0.0, 0.0};  ///< The boundary's angular velocity (about the orientation axis)
    scal3 dW = {0.0, 0.0, 0.0};  ///< The change in boundary angular velocity this timestep

    // State vectors used for collisions
    dBoolView d_neighbourCellMask;  ///< Mask of the cells considered neighbouring to the boundary
    dBoolView d_neighbourParticleMask;  ///< Mask of the particles in neighbouring cells
    dBoolView d_collidedParticleMask;  ///< Mask containing the particles that have collided with the boundary this timestep
    dScalView d_crossTimes;  ///< View of the collision cross times (in simulation time units, not timestep fraction)
    dScal3View d_boundaryNormals;  ///< View of the boundary normals at the collision points. MUST BE UNIT VECTOR
    dScal3View d_boundaryTangents;  ///< View of the boundary tangents at the collision points. MUST BE UNIT VECTOR

private:  // internal state
    // Boundary identification
    std::string name_;  ///< Name of the boundary (only specifies type)
    size_t boundaryID_;  ///< Unique integer ID of the boundary

    // Internal helper objects
    CellCornerList cellCorners_;
    YAML::Node configNode_;

    // Internal boundary management functions
    // Neighbours
    void updateNeighbourCells();
    void updateNeighbourParticles();
    // Applying boundary rules
    void applyBoundaryRules(LoopMask collidedMask);

    // Main abstract interface functions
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
    virtual void computeAbstractCollisionProperties(LoopMask collidedMask, dScalView crossTimes,
        dScal3View collisionNormals, dScal3View collisionTangents) = 0;

    // Auxilliary abstract interface functions
    /// Parses and initialises the abstract boundary state variables from the provided YAML node. WILL BE CALLED TWICE.
    virtual void parseInitAbstractBoundary(const YAML::Node& node) = 0;
    /// Resets the abstract state variables of the boundary between timesteps
    virtual void resetAbstractState() = 0;
    /// (Optional) "Virtual variable" to indicate whether the boundary is ALLOWED to be motile or not
    virtual bool mobileAllowed() { return true; }
};



#endif //ABSTRACTBOUNDARY_H
