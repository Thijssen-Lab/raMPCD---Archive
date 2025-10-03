#ifndef SIMULATION_H
#define SIMULATION_H

#include "IO/Input/SimulationConfiguration.h"
#include "Core/Context/SimContext.h"
#include "Core/GridHandler/GridHandler.h"
#include "Collision/CollisionManager.h"
#include "Boundary/BoundaryManager.h"
#include "IO/Output/OutputManager.h"

///
/// @brief Main class for managing the simulation.
///
class Simulation {
public:
    explicit Simulation(const SimulationConfiguration& config, const std::string& outputDirectory);

    void runSimulation();

private:
    // Main simulation state
    SimContext<> ctx;  ///< Main (device) simulation context
    HostSimContext h_ctx;  ///< Host context to be mirrored

    // Simulation component handlers
    GridHandler<> gridHandler;  ///< Manages the grid state (binning, local properties, grid shift)
    CollisionManager collisionManager;  ///< Manages collision operations
    OutputManager outputManager;  ///< Manages output operations
    BoundaryManager boundaryManager;  ///< Manages simulation boundaries (walls)

    // Main timestep function
    void timestep(bool mainLoop = false);

    // Operations within the timestep
    void applyGravity();
    void streamMPCD();
    void tryApplyPBC();

    // Configuration & initialisation
    SimulationConfiguration config_;
    std::string outputDirectory_;
    void interpretConfiguration(SimulationConfiguration cfg);
    void initialise();
    void initParticles();

};



#endif //SIMULATION_H
