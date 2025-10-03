#include "RandPosition.h"

/*!
    @brief Initialises a given number of particles in the simulation context, starting from a given index.

    @param ctx The simulation context in which to initialise the particles.
    @param particleMask A mask view indicating which particles to initialise.
    @param initialiserNode The YAML node containing (potentially) more initialiser-specific parameters.
 */
void RandPosition::initialiseParticles(SimContext<> &ctx, dBoolView particleMask, YAML::Node initialiserNode) {
    // prepare the loop mask for initialisation
    LoopMask loopMask(particleMask);
    loopMask.init();

    auto particlePositions = Cabana::slice<PMem::Q>(ctx.particleList);
    Kokkos::parallel_for(
        "RandPosition: Initialise particles",
        loopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int i) {
            int globalIdx = loopMask.getGlobalID(i);  // AoSoA index of particular particle
            auto gen = ctx.randPool.get_state();

            for (size_t j = 0; j < ctx.simParam.dim; ++j) {
                // generate a random position in the domain
                particlePositions(globalIdx, j) = gen.drand(0, ctx.simParam.simDomain[j]);
            }

            ctx.randPool.free_state(gen);  // free the state after use
        }
    );
}