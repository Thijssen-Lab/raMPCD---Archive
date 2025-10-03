#ifndef VELOUT_H
#define VELOUT_H

#include "IO/Output/Outputs/AbstractOutput.h"
#include "Utils/Factories/Registrar.h"

/// @brief Output class for writing cell velocities to a file.
class VelOut : public AbstractOutput {
public:
    void doOutput() override;
    // void doProcessing(SimContext<> d_ctx) override; // Optional, not needed.

private:
    // void parseInitAbstract(const YAML::Node& configNode) override; // Optional, not needed.
    std::string getOutputHeader() override;

    // registrator
    static Registrar<AbstractOutput, VelOut> reg;  ///< Registration object for the factory
};

Registrar<AbstractOutput, VelOut> VelOut::reg("VelOut");


#endif //VELOUT_H
