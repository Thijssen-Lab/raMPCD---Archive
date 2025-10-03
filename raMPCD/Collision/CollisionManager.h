#ifndef COLLISIONMANAGER_H
#define COLLISIONMANAGER_H

#include <vector>
#include <memory>

#include <yaml-cpp/yaml.h>

#include "Core/Context/SimContext.h"
#include "Collision/CollisionOperators/AbstractCollisionOperator.h"

/*!
    @brief Class that manages collision operations in the simulation.
*/
class CollisionManager {
public:
    CollisionManager(SimContext<>& ctx) : ctx_(ctx) {}

    void prepareCollisionManager(const YAML::Node& collisionConfig);

    void evaluateCollisionStack();

private:
    SimContext<>& ctx_; ///< Reference to main sim context

    // Collision manager internal state (and state handling)
    bool isInitialised_ = false; ///< Whether the collision manager has been initialised
    void ensureInitialised() const;

    // Updated velocities for collision handling
    dScal3View pUpdatedVel_;  ///< View to hold collision-updated particle velocities for each timestep (\Xi in collision equation)

    // Collision stack
    std::vector<std::unique_ptr<AbstractCollisionOperator>> collisionStack_;  ///< The list of collision operators to evaluate
};

void checkMomentumConservation(SimContext<> ctx_, dScal3View pUpdatedVel_);  // helper function to check momentum conservation


#endif //COLLISIONMANAGER_H
