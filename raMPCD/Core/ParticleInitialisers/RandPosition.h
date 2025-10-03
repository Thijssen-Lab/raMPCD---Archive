#ifndef RANDPOSITION_H
#define RANDPOSITION_H

#include "Core/ParticleInitialisers/IParticleInitialiser.h"
#include "Utils/LoopMask/LoopMask.h"
#include "Utils/Factories/Registrar.h"

/// @brief Initialises particles in random positions in the domain
class RandPosition : public IParticleInitialiser {
public:
    void initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) override;

    bool affectsPosition() const override {
        return true;
    }

private:
    static Registrar<IParticleInitialiser, RandPosition> reg;  ///< registration object for the factory
};

Registrar<IParticleInitialiser, RandPosition> RandPosition::reg("RandPosition");

#endif //RANDPOSITION_H
