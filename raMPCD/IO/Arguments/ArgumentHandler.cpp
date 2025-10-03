#include <string>

#include <argparse/argparse.hpp>

#include "ArgumentHandler.h"
#include "IO/Logger/LogLevel.h"
#include "Utils/GitStatus.h"

ArgumentHandler::ArgumentHandler(int argc, char* argv[]) {
    argc_ = argc;
    argv_ = argv;

    // Set up the argument parser
    argparse::ArgumentParser programParser(argv_[0], GitStatus::GetVersion());

    // Prepare the argument descriptions
    programParser.add_argument("-i", "--input")
        .help("Path to the input configuration file")
        .required()
        .action([](const std::string& value) { return value; });
    programParser.add_argument("-o", "--output")
        .help("Path to the output directory")
        .required()
        .action([](const std::string& value) { return value; });
    programParser.add_argument("-L", "--log-level")
        .help("Set the log level (e.g., CRITICAL, INFO, DEBUG)")
        .action([](const std::string& value) {
            if (value == "CRITICAL") {
                return std::optional<LogLevel>(LogLevel::Critical);
            }
            if (value == "INFO") {
                return std::optional<LogLevel>(LogLevel::Info);
            }
            if (value == "DEBUG") {
                return std::optional<LogLevel>(LogLevel::Debug);
            }
            throw std::runtime_error("Invalid log level '" + value + "'.");
        });

    // Parse the arguments
    try {
        programParser.parse_args(argc_, argv_);
    } catch (const std::runtime_error& e) {
        std::cerr << "Error parsing arguments: " << e.what() << std::endl;
        std::cerr << programParser;
        exit(EXIT_FAILURE);
    }

    // Extract the arguments
    configPath_ = programParser.get<std::string>("--input");
    outputDirectory_ = programParser.get<std::string>("--output");
    if (programParser.is_used("--log-level")) {
        logLevel_ = programParser.get<std::optional<LogLevel>>("--log-level");
    } else {
        logLevel_ = std::nullopt;  // Default to no log level specified
    }
}

