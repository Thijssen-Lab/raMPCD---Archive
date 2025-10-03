#ifndef ANDERSENCOLLISIONOPERATOR_H
#define ANDERSENCOLLISIONOPERATOR_H

#include "Collision/CollisionOperators/AbstractCollisionOperator.h"
#include "Utils/types.h"
#include "Utils/Factories/Registrar.h"

/*!
    @brief Andersen collision operator

    @details Implements the Andersen thermostated collision operator. This generates random velocities for each
    particle i of mass m from a Maxwell-Boltzmann distribution with thermal energy KbT. This preserves the temperature
    of each cell, rather than the kinetic energy. As such, this collision operator also acts as a thermostat. See H.
    Noguchi, N. Kikuchi, and G. Gompper, Europhysics Letters 78, 10005 (2007).
*/
class AndersenCollisionOperator : public AbstractCollisionOperator {
public:
    // Interface functions for management of the collision operator
    /// @brief Function to initialise the collision operator state variables, and loads additional parameters from the configuratoin
    void parseInitAbstract(const YAML::Node &config) override;
    /// @brief Resets the internal state of the collision operator between timesteps
    void resetState() override;
    // Below is not required here
    // /// @brief Gets required properties for the collision operator
    // virtual PropertyDependency getRequiredProperties() const {
    //     return PropertyDependency();  // Default implementation returns an empty dependency
    // }

    // main function
    void evaluate(dScal3View particleUpdatedVelocities) override;

protected:  // shared state with derived members
    dScal3View generatedVelocities_;  ///< View to store the generated velocities for each particle
    dScal3View cellResidualVelocityBuffer_;  ///< Buffer to store the residual velocity of each cell

private:
    // registrator
    static Registrar<AbstractCollisionOperator, AndersenCollisionOperator> reg;  ///< Registration object for the factory
};

#endif //ANDERSENCOLLISIONOPERATOR_H
