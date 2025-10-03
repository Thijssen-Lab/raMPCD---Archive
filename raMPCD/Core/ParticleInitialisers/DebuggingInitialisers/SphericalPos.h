#ifndef SPHERICALPOS_H
#define SPHERICALPOS_H

#include "Core/ParticleInitialisers/IParticleInitialiser.h"
#include "Utils/LoopMask/LoopMask.h"
#include "Utils/Factories/Registrar.h"

/// @brief Initialises particles in a fixed position in a sphere shape
class SphericalPos : public IParticleInitialiser {
public:
    void initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) override;

    bool affectsPosition() const override {
        return true;
    }

private:
    static Registrar<IParticleInitialiser, SphericalPos> reg;  ///< registration object for the factory
};

Registrar<IParticleInitialiser, SphericalPos> SphericalPos::reg("DEBUG-SphericalPos");



#endif //SPHERICALPOS_H
