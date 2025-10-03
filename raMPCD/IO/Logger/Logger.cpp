#include <stdexcept>
#include <iomanip>
#include <iostream>

#include "Logger.h"


Logger& Logger::Log() {
    static Logger instance;
    return instance;
}

///
/// @brief Initialises the Logger with the provided configuration and output directory.
///
/// @param config
/// Simulation configuration containing the intended logging level and other parameters.
/// @param logLevel
/// Override to the log level specified in the configuration. If not provided, the log level from the configuration will be used.
///
void Logger::initialise(const SimulationConfiguration& config, const std::optional<LogLevel>& logLevel) {
    if (initialised_) {
        throw std::runtime_error("Logger already initialised.");
    }

    // set the target log level
    if (logLevel.has_value()) {
        targetLogLevel_ = logLevel.value();  // prioritise the provided log level if present
    } else {
        targetLogLevel_ = config.simulatorConfig.loggingLevel; // Use the level from the configuration
    }

    initialised_ = true;
}

///
/// @brief Logs a line with the specified log level and message, optionally with specific log tags.
///
/// @param level
/// The log level for the message, indicating its severity or importance.
/// @param message
/// The message to log
///
void Logger::logLine(LogLevel level, const std::string& message) {
    if (!initialised_) {
        throw std::runtime_error("Logger not initialised. Call initialise() before logging.");
    }

    if (shouldLog(level)) {
        writeLog(message);
    }
}

///
/// @brief Logs a line with the specified log level and message, optionally with specific log tags.
///
/// @param level
/// The log level for the message, indicating its severity or importance.
/// @param message
/// The message to log
///
void Logger::logLine(const LogLevel level, const std::stringstream& message) {
    logLine(level, message.str());
}

///
/// @brief Logs a line with the specified log level and message, optionally with specific log tags.
///
/// @param level
/// The log level for the message, indicating its severity or importance.
/// @param message
/// The message to log
///
void Logger::operator()(const LogLevel level, const std::string& message) {
    logLine(level, message);
}

///
/// @brief Logs a line with the specified log level and message, optionally with specific log tags.
///
/// @param level
/// The log level for the message, indicating its severity or importance.
/// @param message
/// The message to log
///
void Logger::operator()(const LogLevel level, const std::stringstream& message) {
    logLine(level, message);
}

///
/// @brief Check if the logger should log a message at the specified log level.
///
/// @param level
/// The log level to check against the target log level.
/// @return
/// True if the logger should log messages at the specified level, false otherwise.
///
bool Logger::shouldLog(LogLevel level) {
    if (static_cast<int>(level) <= static_cast<int>(targetLogLevel_)) {
        return true;
    }
    return false;
}

///
/// @brief Perform the actual logging of the message.
/// @param message The message to log.
///
void Logger::writeLog(const std::string& message) {
    std::cout << message << std::endl; // Log to console
}
