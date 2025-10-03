#ifndef BOUNDARYMANAGER_H
#define BOUNDARYMANAGER_H

#include <vector>
#include <memory>

#include <yaml-cpp/yaml.h>

#include "Core/Context/SimContext.h"
#include "Boundary/Boundaries/AbstractBoundary/AbstractBoundary.h"
#include "Core/GridHandler/Types/CellCorner.h"

class BoundaryManager {
public:
    BoundaryManager(SimContext<> &ctx) : ctx_(ctx) {}

    // Initialisation
    void prepareBoundaryManager(const YAML::Node& boundaryConfig, CellCornerList cellCorners);
    void reinitialiseBoundaries();

    // Main entrypoints in the timestep function
    void evaluateBoundaryInteractions();
    void applyPhantomParticles();

    // Utility functions
    scal getAccessibleVolume();
    void checkCollisionsAll(dScal3View pPos, LoopMask mask, dBoolView collidedMask);
    bool hasMobileBoundaries() const { return hasMobileBCs_; }

private:
    SimContext<>& ctx_;  ///< Reference to the main sim context

    // Internal state
    bool hasMobileBCs_ = false;  ///< Whether mobile boundaries are present in the simulation
    CellCornerList cellCorners_;  ///< AoSoA containing the cell edge points (used to find neighbouring cells for boundaries)

    // Internal methods
    void evaluateMobileBoundaryInteractions();

    // List of boundaries
    std::vector<std::unique_ptr<AbstractBoundary>> boundaries_;  ///< List of boundary objects in the simulation
};



#endif //BOUNDARYMANAGER_H
