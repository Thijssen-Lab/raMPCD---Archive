#ifndef TOTALENERGY_H
#define TOTALENERGY_H

#include "IO/Output/Outputs/AbstractOutput.h"
#include "Utils/Factories/Registrar.h"

class TotalEnergy : public AbstractOutput {
public:
    void doOutput() override;
    // void doProcessing(SimContext<> d_ctx) override; // Optional, not needed.

private:
    // void parseInitAbstract(const YAML::Node& configNode) override; // Optional, not needed.
    std::string getOutputHeader() override;

    // registrator
    static Registrar<AbstractOutput, TotalEnergy> reg;  ///< Registration object for the factory
};

Registrar<AbstractOutput, TotalEnergy> TotalEnergy::reg("TotalEnergy");


#endif //TOTALENERGY_H
