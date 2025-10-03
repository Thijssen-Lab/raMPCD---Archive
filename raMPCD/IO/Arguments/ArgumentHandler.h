#ifndef ARGUMENTHANDLER_H
#define ARGUMENTHANDLER_H

#include <optional>

#include "IO/Logger/LogLevel.h"


///
/// @brief Class responsible for processing command line arguments
///
class ArgumentHandler {
public:
    ArgumentHandler(int argc, char *argv[]);

    // Getters for the processed arguments
    [[nodiscard]] std::string getConfigPath() const {
        return configPath_;
    }
    [[nodiscard]] std::string getOutputDirectory() const {
        return outputDirectory_;
    }
    [[nodiscard]] std::optional<LogLevel> getLogLevel() const {
        return logLevel_;
    }

private:
    int argc_;
    char **argv_;

    // actual arguments
    std::string configPath_;
    std::string outputDirectory_;
    std::optional<LogLevel> logLevel_;
};



#endif //ARGUMENTHANDLER_H
