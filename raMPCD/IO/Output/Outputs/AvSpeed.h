#ifndef AVSPEED_H
#define AVSPEED_H

#include "IO/Output/Outputs/AbstractOutput.h"
#include "Utils/Factories/Registrar.h"

/// @brief Output class for outputting a scalar average speed field to a file
class AvSpeed : public AbstractOutput {
public:
    void doOutput() override;
    // void doProcessing(SimContext<> d_ctx) override; // Optional, not needed.

private:
    // void parseInitAbstract(const YAML::Node& configNode) override; // Optional, not needed.
    std::string getOutputHeader() override;

    // registrator
    static Registrar<AbstractOutput, AvSpeed> reg;  ///< Registration object for the factory
};

Registrar<AbstractOutput, AvSpeed> AvSpeed::reg("AvSpeed");



#endif //AVSPEED_H
