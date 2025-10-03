#ifndef CONFIGREADER_H
#define CONFIGREADER_H

#include <string>
#include <utility>

#include "yaml-cpp/yaml.h"

#include "SimulationConfiguration.h"

///
/// @brief Class responsible for reading the simulation configuration from a file and populating a SimulationConfiguration object.
///
class ConfigReader {
public:
    explicit ConfigReader(std::string configPath)
        : configPath(std::move(configPath)) {};

    SimulationConfiguration get();

private:
    std::string configPath;

    MPCDCoreConfig getCoreConfig(const YAML::Node& configNode) const;
    std::vector<MPCDSpeciesConfig> getSpeciesConfigs(const YAML::Node& configNode) const;
    SimulatorConfig getSimulatorConfig(const YAML::Node& configNode) const;
};

#endif //CONFIGREADER_H
