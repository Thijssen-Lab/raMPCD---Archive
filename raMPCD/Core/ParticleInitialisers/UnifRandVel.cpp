#include "UnifRandVel.h"

/*!
    @brief Initialises a given number of particles in the simulation context, starting from a given index.

    @param ctx The simulation context in which to initialise the particles.
    @param particleMask A mask view indicating which particles to initialise.
    @param initialiserNode The YAML node containing (potentially) more initialiser-specific parameters.
 */
void UnifRandVel::initialiseParticles(SimContext<>& ctx, dBoolView particleMask, YAML::Node initialiserNode) {
    LoopMask loopMask(particleMask);
    loopMask.init();

    auto pVel = Cabana::slice<PMem::V>(ctx.particleList);
    auto pSpec = Cabana::slice<PMem::Spec>(ctx.particleList);

    const scal vMax = 1.0;  // Maximum velocity magnitude scalar for the uniform distribution (pre kbt multiplication).

    Kokkos::parallel_for(
        "UnifRandVel: Initialise particles",
        loopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int maskIdx) {
            int globalIdx = loopMask.getGlobalID(maskIdx);  // AoSoA index of particular particle
            scal mass = ctx.speciesList(pSpec(globalIdx)).mass;  // get the mass of the particle's species
            auto gen = ctx.randPool.get_state();  // get the random number generator state

            for (size_t d = 0; d < ctx.simParam.dim; ++d) {
                // v_i = \sqrt{\kbt / m} v_\mathrm{Max} * U(-1, 1)
                pVel(globalIdx, d) = Kokkos::sqrt(KBT / mass) * vMax * gen.drand(-1, 1);
            }

            ctx.randPool.free_state(gen);
        }
    );
}
