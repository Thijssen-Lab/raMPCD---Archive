#ifndef ANGULARANDERSENCOLLISIONOPERATOR_H
#define ANGULARANDERSENCOLLISIONOPERATOR_H

#include "Collision/CollisionOperators/AndersenCollisionOperator.h"

/*!
    @brief Angular Andersen collision operator

    @details Implements the angular momentum conserving Andersen thermostat collision operator. This inherits from the
    basic Andersen operation, computing and applying the angular momentum residual.
*/
class AngularAndersenCollisionOperator : public AndersenCollisionOperator {
public:
    // Interface functions for management of the collision operator
    /// @brief Function to initialise the collision operator state variables, and loads additional parameters from the configuratoin
    void parseInitAbstract(const YAML::Node &config) override;
    /// @brief Resets the internal state of the collision operator between timesteps
    void resetState() override;
    /// @brief Gets required properties for the collision operator
    virtual PropertyDependency getRequiredProperties() const {
        auto dep = PropertyDependency();
        dep.inertiaTensor = true;  // this operator requires the inertia tensor to be computed
        return dep;
    }

    // main function
    void evaluate(dScal3View particleUpdatedVelocities) override;

private:
    // internal state
    dScal3View particleRelPositions_;  ///< Relative positions of each particle to its cell COM
    dScal3View cellAngularMomentumBuffer_;  ///< Computed angular momentum for each cell
    dScal3View cellAngularBuffer_;  ///< Buffer to store the angular velocity correction for each cell

    // registrator
    static Registrar<AbstractCollisionOperator, AngularAndersenCollisionOperator> reg;  ///< Registration object for the factory
};


#endif //ANGULARANDERSENCOLLISIONOPERATOR_H
