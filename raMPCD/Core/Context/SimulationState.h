#ifndef SIMULATIONSTATE_H
#define SIMULATIONSTATE_H

/*!
    @brief Struct that holds the current state of the simulation.
 */
struct SimulationState {
    int currentStep = 0;  ///< Current simulation step
    double simulationTime = 0.0;  ///< Current simulation time
    bool isWarmup = false;  ///< Whether the simulation is currently in warmup phase
};

#endif //SIMULATIONSTATE_H
