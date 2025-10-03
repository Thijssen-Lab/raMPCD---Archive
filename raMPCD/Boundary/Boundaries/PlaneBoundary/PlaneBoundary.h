#ifndef PLANEBOUNDARY_H
#define PLANEBOUNDARY_H

#include "Boundary/Boundaries/AbstractBoundary/AbstractBoundary.h"
#include "Utils/Factories/Registrar.h"

/*!
    @brief Implementation of an (infinite) plane boundary.

    @details This class implements an infinite plane boundary, defined by a point on the plane (Q) and a normal vector
    supplied by the user in the YAML configuration file.
*/
class PlaneBoundary : public AbstractBoundary {
public:
    // Main abstract interface functions
    void checkAbstractCollisions(dScal3View pPos, LoopMask mask, dBoolView collidedMask) override;

private:
    // private state
    scal3 planeNormal_ = {0.0, 0.0, 0.0};  ///< The normal vector of the plane (stored as unit vector)
    scal3 planeTangent_ = {0.0, 0.0, 0.0};  ///< Computed tangent vector of the plane (stored as unit vector)

    // Main abstract interface functions
    void computeAbstractCollisionProperties(LoopMask collidedMask, dScalView crossTimes,
        dScal3View collisionNormals, dScal3View collisionTangents) override;

    // Auxilliary abstract interface functions
    void parseInitAbstractBoundary(const YAML::Node& node) override;
    void resetAbstractState() override;
    /// (Optional) "Virtual variable" to indicate whether the boundary is ALLOWED to be motile or not
    bool mobileAllowed() override { return false; }

    // registrator
    static Registrar<AbstractBoundary, PlaneBoundary> reg;  ///< Registration object for the factory
};

Registrar<AbstractBoundary, PlaneBoundary> PlaneBoundary::reg("Plane");


#endif //PLANEBOUNDARY_H
