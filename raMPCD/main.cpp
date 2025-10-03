#include <iostream>

#include <Kokkos_Core.hpp>

#include "Core/Simulation/Simulation.h"
#include "IO/Arguments/ArgumentHandler.h"
#include "IO/Input/ConfigReader.h"
#include "IO/Logger/Logger.h"
#include "Utils/get_sim_header.h"
#include "Utils/kokkos_helpers.h"

int main(int argc, char *argv[]) {
    // Initialise kokkos arguments first
    Kokkos::ScopeGuard guard(argc, argv);

    // Handle arguments
    ArgumentHandler argumentHandler(argc, argv);

    // Print header
    std::cout << get_sim_header(true) << std::endl;

    // Prepare and get the simulation configuration
    ConfigReader configReader(argumentHandler.getConfigPath());
    SimulationConfiguration simConfig = configReader.get();

    // Initialise the logger
    Logger::Log().initialise(simConfig, argumentHandler.getLogLevel());

    // Print execution space details
    Logger::Log().logLine(LogLevel::All, getKokkosExecutionSpaceDetails());

    Simulation sim(simConfig, argumentHandler.getOutputDirectory());
    sim.runSimulation();

    return 0;
}
