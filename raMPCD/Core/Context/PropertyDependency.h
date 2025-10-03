#ifndef PROPERTYDEPENDENCY_H
#define PROPERTYDEPENDENCY_H

/*!
    @brief Class that represents the dependencies of a simulation feature on properties.

    @details Used by the simulation to determine which non-trivial properties need to be computed for a given
    simulation. For example: the angular conserving Andersen collision operator requires the inertia tensor to be
    computed, which should be marked as a dependency.

    @note Any new properties need to be added to the merge function too!
*/
struct PropertyDependency {
public:
    bool inertiaTensor = false;  ///< Whether the inertia tensor is required

    /// @brief Helper function to "merge" two objects
    void merge(const PropertyDependency& other) {
        inertiaTensor = inertiaTensor || other.inertiaTensor;
    }
};

#endif //PROPERTYDEPENDENCY_H
