#ifndef SIMULATIONCONFIGURATION_H
#define SIMULATIONCONFIGURATION_H

#include <vector>

#include <yaml-cpp/yaml.h>

#include "IO/Input/ConfigurationContainers.h"

///
/// @brief Container for the simulation configuration parameters.
///
struct SimulationConfiguration {
    MPCDCoreConfig coreConfig;  ///< Core MPCD simulation parameters.
    std::vector<MPCDSpeciesConfig> speciesConfigs;  ///< List of species configurations.
    SimulatorConfig simulatorConfig;  ///< Simulator configuration parameters.
    YAML::Node collisionConfig;  ///< Configuration parameters for collision operators, as a raw YAML nodes
    YAML::Node boundaryConfig;  ///< Configuration parameters for boundaries, as a raw YAML node.
    YAML::Node outputConfig;  ///< Configuration parameters for sim outputs, as a raw YAML node.
};



#endif //SIMULATIONCONFIGURATION_H
