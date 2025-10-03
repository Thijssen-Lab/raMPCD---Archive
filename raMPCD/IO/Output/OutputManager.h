#ifndef OUTPUTMANAGER_H
#define OUTPUTMANAGER_H

#include <memory>

#include "yaml-cpp/yaml.h"

#include "Core/Context/SimContext.h"
#include "IO/Output/Writers/IOutputWriter.h"
#include "IO/Output/Outputs/AbstractOutput.h"

class AbstractOutput;  // Forward declaration to avoid circular dependency

/*!
    @brief Class that manages the (non-logging) output operations of the simulation.
*/
class OutputManager {
public:
    /// @brief Primary constructor for the OutputManager class
    OutputManager(SimContext<> &ctx, const std::string& outputDirectory) : ctx_(ctx), outputDirectory_(outputDirectory) {
        // Ensure the output file path ends with a slash
        if (!outputDirectory_.empty() && outputDirectory_.back() != '/') {
            outputDirectory_ += '/';
        }
    }
    void prepareOutputManager(HostSimContext &host_ctx, const std::string& writerString, const YAML::Node& outputConfig,
        hBoolView paddingMask);

    // Output management
    IOutputWriter* requestOutputWriter(const std::string& writerString = "");

    // Main output related operations
    void doOutputProcessing() const;
    bool tryDoOutput() const;

private:
    // simulation context references
    SimContext<> &ctx_;  ///< Reference to the simulation context
    HostSimContext* h_ctx_ = nullptr;  ///< Pointer to host sim context

    // Output manager state
    std::string outputDirectory_ = "";  ///< Directory where output files are written (terminated with /)
    bool isInitialised_ = false;  ///< Whether the output manager has been fully initialised
    void ensureInitialised() const;

    // Writer management
    std::map<std::string, std::unique_ptr<IOutputWriter>> writers_;  ///< Map of the various output writers
    IOutputWriter* primaryWriter_ = nullptr;  ///< Pointer to the primary output writer (the one that is used by default, set in simulation config)

    // Output management
    hBoolView validOutputCellMask_;  ///< View of valid output cells (ones that aren't padding cells)
    std::vector<std::unique_ptr<AbstractOutput>> outputs_;  ///< Vector of all the outputs that are managed by this output manager
};



#endif //OUTPUTMANAGER_H
