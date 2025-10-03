#ifndef FLOWOUT_H
#define FLOWOUT_H

#include "IO/Output/Outputs/AbstractOutput.h"
#include "Utils/Factories/Registrar.h"

/// @brief Output class for handling flow fields (time averaged velocities) to a file
class FlowOut : public AbstractOutput {
public:
    void doOutput() override;
    void doProcessing(SimContext<> d_ctx) override;

private:
    void parseInitAbstract(const YAML::Node& configNode) override;
    std::string getOutputHeader() override;

    // registrator
    static Registrar<AbstractOutput, FlowOut> reg;  ///< Registration object for the factory

    // output state
    using FlowView = Kokkos::View<scal**>;  ///< View type for flow data (2D array of scalars)
    int countSinceLastOutput_ = 0;  ///< Counter for the number of timesteps since the last output
    FlowView d_cumulativeFlowSum_;  ///< Cumulative sum of velocities for each cell, used for averaging
};

Registrar<AbstractOutput, FlowOut> FlowOut::reg("FlowOut");


#endif //FLOWOUT_H
