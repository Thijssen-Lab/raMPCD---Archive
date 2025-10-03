#ifndef LOGGER_H
#define LOGGER_H

#include <optional>

#include "IO/Logger/LogLevel.h"
#include "IO/Input/SimulationConfiguration.h"

///
/// @brief Logger class to manage logging to console.
///
/// The logger class is designed as a singleton for easy access throughout the application.
/// All logging will be done by requesting access to the logger through the Logger::Log() method.
/// Logging can then be done using logLine() or the operator() overloads, for both string and stringstream messages.
///
/// @warning
/// If using a stringstream, ensure that you don't try constructing the message if it's not needed (per log level)! Use
/// the shouldLog() method to check before constructing a stringstream message.
///
class Logger {
public:
    // static methods for singleton access
    static Logger& Log();

    // initialisation and setup
    void initialise(const SimulationConfiguration& config, const std::optional<LogLevel>& logLevel = std::nullopt);

    // Main logging functions
    void logLine(LogLevel level, const std::string& message);
    void logLine(LogLevel level, const std::stringstream& message);

    // Operator overloads
    void operator()(LogLevel level, const std::string& message);
    void operator()(LogLevel level, const std::stringstream& message);

    // Utility
    bool shouldLog(LogLevel level);

private:
    Logger() = default; // Private constructor for singleton pattern

    bool initialised_ = false;

    // Configuration
    LogLevel targetLogLevel_;

    // Main logging functions
    static void writeLog(const std::string& message) ;
};



#endif //LOGGER_H
