#ifndef SRDCOLLISIONOPERATOR_H
#define SRDCOLLISIONOPERATOR_H

#include "Collision/CollisionOperators/AbstractCollisionOperator.h"
#include "Utils/types.h"
#include "Utils/Factories/Registrar.h"

/*!
    @brief SRD collision operator

    @details Implements the Stochastic Rotation Dynamics (SRD) collision operator. This involves a rotation of
    `\pm \alpha` around an axis, where `\pm` is chosen with a 50/50 probability.
    This implements two variants of the SRD collision operator:
    1. In 2D, the original SRD operator is used, where the rotation axis is around the z-axis (A. Malevanets and R.
    Kapral, The Journal of Chemical Physics 110, 8605 (1999)).
    2. In 3D, each cell picks one of the three cartesian axes (x, y, z) and rotates around that axis (E. T¨uzel, M.
    Strauss, T. Ihle, and D. M. Kroll, Physical Review E 68, 036701 (2003))
*/
class SRDCollisionOperator : public AbstractCollisionOperator {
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

private:
    scal alpha = Kokkos::numbers::pi / 6;  ///< Rotation angle
    dScal3View diff;  ///< difference from VCM for each particle
    dScalView randRot;  ///< computed rotation angles for each particle
    dScal3View randAxis;  ///< random rotation axis for each cell

    // registrator
    static Registrar<AbstractCollisionOperator, SRDCollisionOperator> reg;  ///< Registration object for the factory
};

Registrar<AbstractCollisionOperator, SRDCollisionOperator> SRDCollisionOperator::reg("SRD");

#endif //SRDCOLLISIONOPERATOR_H
