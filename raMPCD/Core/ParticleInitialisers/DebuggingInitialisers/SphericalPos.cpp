#include "SphericalPos.h"

#include <Math/bool.h>

/*!
    @brief Initialises a given number of particles in the simulation context, starting from a given index.

    @param ctx The simulation context in which to initialise the particles.
    @param particleMask A mask view indicating which particles to initialise.
    @param initialiserNode The YAML node containing (potentially) more initialiser-specific parameters.
 */
void SphericalPos::initialiseParticles(SimContext<>& ctx, dBoolView particleMask, YAML::Node initialiserNode) {
    // first, read the parameters from the input file
    scal3 spherePos = {0.0, 0.0, 0.0};
    scal radius = 0;

    if (!initialiserNode["Pos"]) {
        throw std::runtime_error("SphericalPos initialiser requires a 'Pos' parameter");
    }
    if (initialiserNode["Pos"].size() != 3) {
        throw std::runtime_error("SphericalPos 'Pos' parameter must be 3D");
    }
    for (int i = 0; i < _3D; ++i) spherePos[i] = initialiserNode["Pos"][i].as<scal>();

    if (!initialiserNode["Rad"]) {
        throw std::runtime_error("SphericalPos initialiser requires a 'Rad' parameter");
    }
    radius = initialiserNode["Rad"].as<scal>();

    LoopMask loopMask(particleMask);
    loopMask.init();
    auto pPos = Cabana::slice<PMem::Q>(ctx.particleList);
    auto &randPool = ctx.randPool;
    auto dim = ctx.simParam.dim;
    Kokkos::parallel_for(
        "SphericalPos: Initialise particles",
        loopMask.getRangePolicy(),
        KOKKOS_LAMBDA(const int maskIdx) {
            int globalIdx = loopMask.getGlobalID(maskIdx);  // AoSoA index of particular particle
            auto gen = randPool.get_state();  // get the random number generator state

            if (dim == _2D) {
                scal r = radius * Kokkos::sqrt(gen.drand(0.0, 1.0));  // random radius in [0, radius]
                scal theta = gen.drand(0, 2 * Kokkos::numbers::pi);
                pPos(globalIdx, 0) = spherePos[0] + r * cos(theta);
                pPos(globalIdx, 1) = spherePos[1] + r * sin(theta);
            } else {
                scal r = radius * Kokkos::cbrt(gen.drand(0.0, 1.0));  // cube root for 3D
                scal z = 2 * gen.drand(0.0, 1.0) - 1.0;  // z in [-1, 1]
                scal t = 2 * Kokkos::numbers::pi * gen.drand(0.0, 1.0);  // theta in [0, 2pi]
                scal xy = Kokkos::sqrt(1.0 - z * z);
                scal x = xy * Kokkos::cos(t);
                scal y = xy * Kokkos::sin(t);
                pPos(globalIdx, 0) = spherePos[0] + r * x;
                pPos(globalIdx, 1) = spherePos[1] + r * y;
                pPos(globalIdx, 2) = spherePos[2] + r * z;
            }

            randPool.free_state(gen);
        }
    );
}
