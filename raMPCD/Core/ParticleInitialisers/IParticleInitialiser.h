#ifndef PARTICLEINITIALISER_H
#define PARTICLEINITIALISER_H

#include <yaml-cpp/yaml.h>

#include "Core/Context/SimContext.h"
#include "Utils/types.h"

/// @brief Base class for particle initialisers
class IParticleInitialiser {
public:
    /// @brief Optional virtual destructor
    virtual ~IParticleInitialiser() = default;

    /*!
        @brief Initialises a given number of particles in the simulation context, starting from a given index.

        @param ctx The simulation context in which to initialise the particles.
        @param particleMask A mask view indicating which particles to initialise.
        @param initialiserNode The YAML node containing (potentially) more initialiser-specific parameters.
     */
    virtual void initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) = 0;

    /// @brief Returns whether this initialiser affects particle positions (used for boundary condition logic).
    virtual bool affectsPosition() const {
        return true;
    }
};

#endif //PARTICLEINITIALISER_H
