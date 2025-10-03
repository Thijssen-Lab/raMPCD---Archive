#ifndef CONFIGURATIONCONTAINERS_H
#define CONFIGURATIONCONTAINERS_H

#include <yaml-cpp/yaml.h>

#include "IO/Logger/LogLevel.h"
#include "Utils/types.h"
#include "Utils/defines.h"

///
/// @brief Core MPCD simulation parameters
///
struct MPCDCoreConfig {
    int dim = 2;   ///< Dimensionality of the system (2D or 3D).
    int domainSize[_3D] = {10, 10, 1};  ///< Size of the system in each dimension (2d is a slice with height of 1).
    scal dt = 0.1;  ///< Time step size for the simulation.
    int simulationSteps = 1000;  ///< Total number of simulation steps to run.
    int warmupSteps = 0;  ///< Number of warmup steps (no output, boundaries pinned) before the actual simulation starts.
    bool galileanInvariance = true;  ///< Whether to apply Galilean invariance correction (ie, grid shift)
    bool periodicDomain = true;  ///< Whether the domain has a periodic wrapper around it or not
    scal3 grav = {0.0, 0.0, 0.0};  ///< Gravitational acceleration vector for the simulation (default is no gravity).
};

///
/// @brief Container for an individual species of MCPD particle
///
/// @note This is not the actual species object itself, but a helper container for initialisation etc.
///
struct MPCDSpeciesConfig {
    int pop = 1000;  ///< Population size of the species (number of particles).
    scal dens = 0.0;  ///< Number density of the species (particles per cell).
    scal mass = 1.0;  ///< Mass of each particle in this species.
    scal3 grav = {0.0, 0.0, 0.0};  ///< Gravitational acceleration vector for the species (default is no gravity).
    std::vector<YAML::Node> initialisers;  ///< List of particle initialiser yaml nodes for this species.
};

///
/// @brief Container for the simulation configuration parameters.
///
struct SimulatorConfig {
    int seed = -1;  ///< Seed for random number generation, -1 means no seed is set (random seed).
    LogLevel loggingLevel = LogLevel::Info;  ///< Intended logging level for the simulation.
    std::string writerString = "TextWriter";  ///< Output writer string, used to create the output writer instance.
};

#endif //CONFIGURATIONCONTAINERS_H
