#include "yaml-cpp/yaml.h"

#include "ConfigReader.h"

///
/// @brief Reads the configuration from the specified file path and returns a SimulationConfiguration object.
///
/// @return SimulationConfiguration object containing the configuration data.
///
SimulationConfiguration ConfigReader::get() {
    SimulationConfiguration config; // the configuration object to be populated

    // prepare parsing of the YAML file, do so safely
    YAML::Node configNode;
    try {
        configNode = YAML::LoadFile(configPath);
    } catch (const YAML::Exception& e) {
        throw std::runtime_error("Failed to load configuration file: " + std::string(e.what()));
    }

    // MPCD-Core
    if (!configNode["MPCD-Core"]) {
        throw std::runtime_error("Configuration file does not contain mandatory 'MPCD-Core' section.");
    }
    config.coreConfig = getCoreConfig(configNode["MPCD-Core"]);
    // Species
    config.speciesConfigs = getSpeciesConfigs(configNode["Species"]);
    // Simulator
    config.simulatorConfig = getSimulatorConfig(configNode["Simulator"]);

    // Collision configs (as a raw YAML node, since these are parsed individually by AbstractCollisionOperator)
    if (!configNode["Collision"]) {
        throw std::runtime_error("Configuration file does not contain 'Collision' section.");
    }
    config.collisionConfig = configNode["Collision"];

    // Boundary configs (as raw YAML node, since these are parsed individually by AbstractBoundary)
    if (!configNode["Boundary"]) {
        throw std::runtime_error("Configuration file does not contain 'Boundary' section.");
    }
    config.boundaryConfig = configNode["Boundary"];

    // Output configs (as raw YAML node, since these are parsed individually by AbstractOutput)
    if (!configNode["Output"]) {
        throw std::runtime_error("Configuration file does not contain 'Output' section.");
    }
    config.outputConfig = configNode["Output"];

    return config;
}

///
/// @brief Performs parsing to extract the MPCDCoreConfig object from the provided YAML node.
///
/// @param configNode YAML node that contains the core configuration parameters.
/// @return MPCDCoreConfig object.
///
MPCDCoreConfig ConfigReader::getCoreConfig(const YAML::Node& configNode) const {
    MPCDCoreConfig config; // object to return

    // Domain
    if (!configNode["Domain"]) { // necessary
        throw std::runtime_error("Configuration file does not contain 'Domain' section under 'MPCD-Core'.");
    }
    YAML::Node domainNode = configNode["Domain"];
    config.dim = domainNode.size();
    if (!(config.dim == 2 || config.dim != 3)) {
        throw std::runtime_error("Invalid domain dimensionality, must be 2 or 3.");
    }
    for (size_t i = 0; i < domainNode.size(); i++) {
        config.domainSize[i] = domainNode[i].as<int>();
        if (config.domainSize[i] <= 0) {
            throw std::runtime_error("Domain size must be positive.");
        }
    }

    if (configNode["dt"]) { // timestep size
        config.dt = configNode["dt"].as<scal>();
    }

    if (configNode["SimSteps"]) { // total number of simulation steps
        config.simulationSteps = configNode["SimSteps"].as<int>();
    }

    if (configNode["WarmupSteps"]) { // number of warmup steps
        config.warmupSteps = configNode["WarmupSteps"].as<int>();
    }

    if (configNode["GalileanInvariance"]) { // whether to apply Galilean invariance correction
        config.galileanInvariance = configNode["GalileanInvariance"].as<bool>();
    }

    if (configNode["PeriodicDomain"]) { // whether the domain is periodic
        config.periodicDomain = configNode["PeriodicDomain"].as<bool>();
    }
    if (configNode["PBC"]) {  // override for the above
        config.periodicDomain = configNode["PBC"].as<bool>();
    }

    YAML::Node gravNode = configNode["Grav"]; // gravitational acceleration vector
    if (gravNode) {
        if (gravNode.size() != _3D) {
            throw std::runtime_error("Gravitational acceleration vector must have 3 components.");
        }
        for (size_t i = 0; i < _3D; i++) {
            config.grav[i] = gravNode[i].as<scal>();
        }
    }

    return config;
}

///
/// @brief Extracts species configurations from the provided YAML node.
///
/// @param configNode YAML node that contains the species configurations.
/// @return Constructed std::vector<MPCDSpeciesConfig> containing the species configurations.
///
std::vector<MPCDSpeciesConfig> ConfigReader::getSpeciesConfigs(const YAML::Node& configNode) const {
    std::vector<MPCDSpeciesConfig> configs;

    // if no species was provided, return a simple default species
    if (!configNode) {
        configs.push_back(MPCDSpeciesConfig());
        return configs;
    }

    // otherwise, need to iterate over each species in the YAML
    for (size_t i = 0; i < configNode.size(); i++) {
        MPCDSpeciesConfig config;
        YAML::Node speciesNode = configNode[i];

        if (speciesNode["Pop"]) { // population size
            config.pop = speciesNode["Pop"].as<int>();
        }
        if (speciesNode["Dens"]) { // number density
            config.dens = speciesNode["Dens"].as<scal>();
        }
        if (speciesNode["Mass"]) { // mass of each particle
            config.mass = speciesNode["Mass"].as<scal>();
        }

        // initialisers
        YAML::Node initNodes = speciesNode["Init"];
        if (!speciesNode["Init"]) {
            // if initialisers were not specified, then we need to use the defaults and construct them
            // make one node, with parameter "Name" set to "RandPosition"
            initNodes = YAML::Node(YAML::NodeType::Sequence);
            initNodes.push_back(YAML::Node(YAML::NodeType::Map));
            initNodes[0]["Name"] = "RandPosition";  // default initialiser for random positions
            // add another with "UnifRandVel"
            initNodes.push_back(YAML::Node(YAML::NodeType::Map));
            initNodes[1]["Name"] = "UnifRandVel";  // default initialiser for uniform random velocities
        }

        config.initialisers.clear();  // reset the initialisers
        // iterate over the string array, add each to list
        for (size_t j = 0; j < initNodes.size(); j++) {
            YAML::Node initNode = initNodes[j];
            config.initialisers.push_back(initNode);
        }

        if (speciesNode["Grav"]) { // gravitational acceleration vector
            YAML::Node gravNode = speciesNode["Grav"];
            if (gravNode.size() != _3D) {
                throw std::runtime_error("Gravitational acceleration vector must have 3 components.");
            }
            for (size_t j = 0; j < _3D; j++) {
                config.grav[j] = gravNode[j].as<scal>();
            }
        }

        configs.push_back(config);
    }
    return configs;
}

///
/// @brief Extracts the simulator configuration from the provided YAML node.
///
/// @param configNode The YAML node that contains the simulator configuration parameters.
/// @return The simulator config options
///
SimulatorConfig ConfigReader::getSimulatorConfig(const YAML::Node& configNode) const {
    SimulatorConfig config;

    if (!configNode) return config;  // return default

    if (configNode["Seed"]) { // random seed
        config.seed = configNode["Seed"].as<int>();
    }
    if (configNode["LoggingLevel"]) { // logging level
        std::string logLevelStr = configNode["LoggingLevel"].as<std::string>();
        try {
            config.loggingLevel = LogLevelFromString(logLevelStr);
        } catch (const std::invalid_argument& e) {
            throw std::runtime_error("Invalid log level specified in config: " + logLevelStr + ". ");
        }
    }
    if (configNode["Writer"]) { // output writer string
        config.writerString = configNode["Writer"].as<std::string>();
        if (config.writerString.empty()) {
            throw std::runtime_error("Output writer string cannot be empty.");
        }
    }

    return config;
}
