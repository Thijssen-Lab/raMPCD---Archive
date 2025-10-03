#ifndef DENSOUT_H
#define DENSOUT_H

#include "IO/Output/Outputs/AbstractOutput.h"
#include "Utils/Factories/Registrar.h"

/// @brief Output class for writing cell-based particle population information to a file.
class DensOut : public AbstractOutput {
public:
    void doOutput() override;
    // void doProcessing(SimContext<> d_ctx) override; // Optional, not needed.

private:
    // void parseInitAbstract(const YAML::Node& configNode) override; // Optional, not needed.
    std::string getOutputHeader() override;

    // registrator
    static Registrar<AbstractOutput, DensOut> reg;  ///< Registration object for the factory
};

Registrar<AbstractOutput, DensOut> DensOut::reg("DensOut");


#endif //DENSOUT_H
