#ifndef ABSTRACTOUTPUT_H
#define ABSTRACTOUTPUT_H

#include <fstream>
#include <string>

#include <yaml-cpp/yaml.h>

#include <IO/Output/Writers/IOutputWriter.h>
#include <IO/Output/OutputManager.h>

class OutputManager;  // Forward declaration to avoid circular dependency

/// @brief Abstract base class for individual output types in the simulation.
class AbstractOutput {
public:
    // initialisers and destructor
    AbstractOutput() = default;
    void initialise(const std::string &outputFilePath, const std::string &outputName, const YAML::Node &config,
                    OutputManager *outputRoot, hBoolView& validOutputCellMask, HostSimContext* h_ctx);
    virtual ~AbstractOutput() {
        terminateFile();
    }

    // Helper getters
    /// @brief Returns the full file path for the output file (including name and extension)
    std::string getOutputFilePath() { return fullFilePath_; }
    std::string getOutputName() { return outputName_; }

    // Main interface functions
    void writeHeader();
    bool shouldOutput(size_t step) const;
    /// @brief Main output function that performs the actual output operation
    virtual void doOutput() = 0;
    /// @brief (Optional) Perform some processing on the simulation context each timestep (ON DEVICE!!)
    virtual void doProcessing(SimContext<> d_ctx) {}

protected:  // shared state with derived outputs
    // File handling
    std::ofstream outputFile_;  ///< Output file stream for writing output data
    IOutputWriter* outputWriter_ = nullptr;  ///< Pointer to the output writer object used for writing output data

    // Output masks
    OutputView maskAndCompactOutput(const OutputView &inputView);
    hBoolView validOutputCellMask_;
    size_t validOutputCellCount_ = 0;  ///< Number of valid output cells (ones that aren't padding cells)

    // Pointer to host context
    HostSimContext* h_ctx_ = nullptr;  ///< Pointer to the host simulation context, used for accessing simulation parameters
private:
    // File handling
    std::string outputName_;  ///< Name of the output file (without extension)
    std::string fullFilePath_;  ///< Full path to the output file (including name and extension)

    // Initialisation and destruction
    void parseConfig(const YAML::Node& configNode, OutputManager *outputRoot);
    void parseConcreteConfig(const YAML::Node& configNode, OutputManager *outputRoot);
    /// @brief (Optional) Parse the virtual (abstract) configuration for the output type, and do extra state initialisation.
    virtual void parseInitAbstract(const YAML::Node& configNode) {}
    void terminateFile();

    // Output state
    size_t dumpInterval_ = 50;  ///< Interval in simulation steps at which to dump output data (default is 50)

    // Output operations
    /// @brief Get the header string for the output file (ideally tab seperated, no newline at end needed)
    virtual std::string getOutputHeader() = 0;


};



#endif //ABSTRACTOUTPUT_H
