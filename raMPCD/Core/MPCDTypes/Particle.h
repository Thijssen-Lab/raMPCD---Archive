#ifndef PARTICLE_H
#define PARTICLE_H

#include <Cabana_Core.hpp>

#include "Utils/types.h"

/// Data types for particles in Cabana methods
using ParticleDataTypes = Cabana::MemberTypes<
    scal3,  // Position
    scal3,  // Velocity
    int,    // Species ID
    int     // Cell ID
>;

/// @brief Accessors for particle data
namespace PMem {
    enum PMem {
        Q = 0,    ///< Particle position
        V = 1,    ///< Particle velocity
        Spec = 2, ///< Particle species ID
        Cell = 3, ///< Cell ID that contains the particle
    };
}

/// @brief Helper type corresponding to a particle
using Particle = Cabana::Tuple<ParticleDataTypes>;

#endif //PARTICLE_H
