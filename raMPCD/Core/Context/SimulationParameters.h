#ifndef SIMULATIONPARAMETERS_H
#define SIMULATIONPARAMETERS_H

#include "Core/Context/PropertyDependency.h"
#include "Utils/defines.h"
#include "Utils/types.h"

///
/// @brief Container for the main simulation parameters stored by the simulator
///
/// Effectively stores the _physical_ simulation metadata.
///
struct SimulationParameters {
public:
    // from MPCDCoreConfig
    size_t dim = 2;  ///< Dimensionality of the system (2D or 3D).
    size_t simDomain[_3D] = {10, 10, 1};  ///< Size of the system in each dimension (NO PADDING).
    scal dt = 0.1;  ///< Time step size for the simulation.
    size_t simulationSteps = 1000;  ///< Total number of simulation steps to run.
    size_t warmupSteps = 1000;  ///< Number of warmup steps (no output, boundaries pinned) before the actual simulation starts.
    bool galileanInvariance = true;  ///< Whether to apply Galilean invariance correction (ie, grid shift)
    bool periodicDomain = true;  ///< Whether the simulation domain is periodic (ie, particles can wrap around)
    bool enableGrav = false;  ///< Whether to enable gravitational acceleration

    // From SimulatorConfig
    int seed = -1;  ///< Seed used in random number generators

    // From species information (everything else stored in the Species View)
    size_t numSpecies = 0;  ///< Number of species in the simulation.
    size_t totalPop = 0;  ///< Total population size across all species.

    // Additional parameters that are computed by the simulation
    size_t domainVolume = 0;  ///< Volume of the simulation domain. ie, number of cells (without padding)
    size_t numCells = 0;  ///< Number of cells in the simulation domain (including padding). Corresponds to size of cell AoSoA.
    scal initialAccessibleVolume = 0.0;  ///< Accessible volume for the particles upon initialisation
    scal numberDensity = 0;  ///< Average number density of particles in the system (particles per cell)
    PropertyDependency requiredProperties;  ///< Properties that are required to be computed by the simulation
};

#endif //SIMULATIONPARAMETERS_H
