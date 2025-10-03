#ifndef ABSTRACTCOLLISIONOPERATOR_H
#define ABSTRACTCOLLISIONOPERATOR_H

#include <yaml-cpp/yaml.h>

#include "Core/Context/SimContext.h"

/*!
    @brief Abstract base class for collision operators

    @details This class serves as a base for all collision operators in the simulation.
*/
class AbstractCollisionOperator {
public:
    // initialisers and destructor
    AbstractCollisionOperator() = default;
    virtual ~AbstractCollisionOperator() = default;
    /// @brief Initialises the collision operator with the provided simulation context and configuration
    void initialise(SimContext<>* ctx, const YAML::Node &config) {
        ctx_ = ctx;  // set the context pointer

        // get the name of the collision operator from the configuration
        name_ = config["Name"].as<std::string>();

        // prepare for use
        parseInitAbstract(config);  // call the abstract initialisation method
        resetState();  // resets the state of the collision operator for use
    }

    // Generic getters
    /// @brief Returns the name of the collision operator
    std::string getName() const {
        return name_;
    }

    // Interface functions for management of the collision operator
    /// @brief Function to initialise the collision operator state variables, and loads additional parameters from the configuratoin
    virtual void parseInitAbstract(const YAML::Node &config) = 0;
    /// @brief Resets the internal state of the collision operator between timesteps
    virtual void resetState() = 0;
    /// @brief (Optional) Gets required properties for the collision operator
    virtual PropertyDependency getRequiredProperties() const {
        return PropertyDependency();  // Default implementation returns an empty dependency
    }

    // Main function for collision operator
    /*!
        @brief Evaluates the collision operator

        @details This function evaluates the given MPCD collision operation on the entire set of particles in the
        simulation. This function is responsible for computing the collision operator function (`\Xi_{i, C}` in the
        MPCD collision equation), and adding the result to the particle velocities view passed as argument

        @tparam particleUpdatedVelocities The view of particle velocities to store the \Xi_{i, C} results in.

        @warning Avoid the use of "particle-in-cell" loops (ie, parallel_for over cells, for loop over particles in
        that cell). This can lead to warp divergence on CUDA builds. Instead, use buffers and reframe the problem as a
        series of parallel_for loops over all particles, or all cells.
    */
    virtual void evaluate(dScal3View particleUpdatedVelocities) = 0;

protected:  // shared state with derived operators
    SimContext<>* ctx_ = nullptr;  ///< Pointer to the sim context

private:
    std::string name_;  ///< Name of the collision operator (for logging and identification purposes)
};

#endif //ABSTRACTCOLLISIONOPERATOR_H
