#ifndef FIXEDVEL_H
#define FIXEDVEL_H

#include "Core/ParticleInitialisers/IParticleInitialiser.h"
#include "Utils/LoopMask/LoopMask.h"
#include "Utils/Factories/Registrar.h"

/// @brief Initialiser that sets a fixed velocity for particles in the simulation.
class FixedVel : public IParticleInitialiser {
public:
    void initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) override;

    bool affectsPosition() const override {
        return false;
    }

private:
    static Registrar<IParticleInitialiser, FixedVel> reg;  ///< registration object for the factory
};

Registrar<IParticleInitialiser, FixedVel> FixedVel::reg("FixedVel");



#endif //FIXEDVEL_H
