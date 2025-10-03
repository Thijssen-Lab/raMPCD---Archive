#ifndef BOUNDARYPROPERTIES_H
#define BOUNDARYPROPERTIES_H

#include "Utils/types.h"

/*!
    @brief Container struct for fixed boundary properties

    @details Contains the the physical properties (mass etc) and the collision properties for a given boundary. These
    should not change during the simulation, and set only during initialisation.
*/
struct BoundaryProperties {
public:
    // Physical properties
    scal mass = 0;  ///< The boundary's mass
    scal3 grav = {0.0, 0.0, 0.0};  ///< The boundary's gravitational acceleration vector
    bool mobile = false;  ///< Whether the boundary is motile

    // Collision properties (N = normal to surface, T = tangent to surface)
    // Multipliers - prefix M
    scal MVN = -1.0;  ///< Multiplier for normal velocity component upon collision (should be negative!)
    scal MVT = 1.0;  ///< Multiplier for tangential velocity component upon collision
    // Adders - prefix A
    scal AVN = 0.0;  ///< Adder for normal velocity component upon collision (for "pumping")
    scal AVT = 0.0;  ///< Adder for tangential velocity component upon collision (for "pumping")
};

#endif //BOUNDARYPROPERTIES_H
