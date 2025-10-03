#ifndef SPHEREBOUNDARY_H
#define SPHEREBOUNDARY_H

#include "Boundary/Boundaries/AbstractBoundary/AbstractBoundary.h"
#include "Utils/Factories/Registrar.h"

/*!
    @brief Implementation of a spherical boundary.

    @details This class implements a sphere shaped boundary, defined by a center position (Q) and a radius
    supplied by the user in the YAML configuration file.
*/
class SphereBoundary : public AbstractBoundary {
public:
    // Main abstract interface functions
    void checkAbstractCollisions(dScal3View pPos, LoopMask mask, dBoolView collidedMask) override;

private:
    // private state
    scal radius_ = 0.0;  ///< The radius of the sphere

    // Main abstract interface functions
    void computeAbstractCollisionProperties(LoopMask collidedMask, dScalView crossTimes,
        dScal3View collisionNormals, dScal3View collisionTangents) override;

    // Auxilliary abstract interface functions
    void parseInitAbstractBoundary(const YAML::Node& node) override;
    void resetAbstractState() override;
    /// (Optional) "Virtual variable" to indicate whether the boundary is ALLOWED to be motile or not
    bool mobileAllowed() override { return true; }

    // registrator
    static Registrar<AbstractBoundary, SphereBoundary> reg;  ///< Registration object for the factory
};

Registrar<AbstractBoundary, SphereBoundary> SphereBoundary::reg("Sphere");



#endif //SPHEREBOUNDARY_H
