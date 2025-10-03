#include "FixedVel.h"

/*!
    @brief Initialises a given number of particles in the simulation context, starting from a given index.

    @param ctx The simulation context in which to initialise the particles.
    @param particleMask A mask view indicating which particles to initialise.
    @param initialiserNode The YAML node containing (potentially) more initialiser-specific parameters.
 */
void FixedVel::initialiseParticles(SimContext<>& ctx, dBoolView particleMask, YAML::Node initialiserNode) {
    // first, read the fixed velocity parameter from the initialiser node
    scal3 fixedVel = {0.0, 0.0, 0.0};  // default to zero velocity
    if (!initialiserNode["VelVector"]) {
        throw std::runtime_error("FixedVel initialiser requires a 'VelVector' parameter in the YAML configuration.");
    }
    if (initialiserNode["VelVector"].size() != 3) {
        throw std::runtime_error("FixedVel initialiser 'VelVector' parameter must be a vector of size 3.");
    }
    fixedVel[0] = initialiserNode["VelVector"][0].as<scal>();
    fixedVel[1] = initialiserNode["VelVector"][1].as<scal>();
    fixedVel[2] = initialiserNode["VelVector"][2].as<scal>();

    LoopMask loopMask(particleMask);
    loopMask.init();

    auto pVel = Cabana::slice<PMem::V>(ctx.particleList);
    Kokkos::parallel_for(
        "FixedVel: Initialise particles",
        loopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int maskIdx) {
            int globalIdx = loopMask.getGlobalID(maskIdx);  // AoSoA index of particular particle

            for (int d = 0; d < _3D; ++d) {
                pVel(globalIdx, d) = fixedVel[d];
            }
        }
    );
}
