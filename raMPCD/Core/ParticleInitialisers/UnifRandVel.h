#ifndef UNIFRANDVEL_H
#define UNIFRANDVEL_H

#include "Core/ParticleInitialisers/IParticleInitialiser.h"
#include "Utils/LoopMask/LoopMask.h"
#include "Utils/Factories/Registrar.h"

/// @brief Initialises particles with a random velocity drawn from a uniform distribution.
class UnifRandVel : public IParticleInitialiser {
public:
    void initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) override;

    bool affectsPosition() const override {
        return false;
    }

private:
    static Registrar<IParticleInitialiser, UnifRandVel> reg;  ///< registration object for the factory
};

Registrar<IParticleInitialiser, UnifRandVel> UnifRandVel::reg("UnifRandVel");


#endif //UNIFRANDVEL_H
