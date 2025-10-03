#include "OutputManager.h"

#include "Math/bool.h"
#include "IO/Logger/Logger.h"
#include "Utils/Factories/TypeFactory.h"

/*!
    @brief Prepares the output manager for actual output

    @param host_ctx The host simulation context to use for parsing output
    @param writerString The string used to create the output writer instance
    @param outputConfig The YAML node that contains the array of ALL outputs to be created
*/
void OutputManager::prepareOutputManager(HostSimContext& host_ctx, const std::string& writerString,
    const YAML::Node& outputConfig, hBoolView paddingMask) {
    Logger::Log().logLine(LogLevel::Debug,
        "OutputManager: Initialising output manager with default writer: " + writerString);

    h_ctx_ = &host_ctx; // store the host context pointer
    h_ctx_->deep_copy_from(ctx_);
    // instantiate the primary output writer and add it to the writer map
    writers_[writerString] = TypeFactory<IOutputWriter>::instance().create(writerString);
    primaryWriter_ = writers_[writerString].get();
    validOutputCellMask_ = Math::Bool::bNot(paddingMask);  // valid output cells are those that are not padding cells

    Logger::Log().logLine(LogLevel::Debug,
        "OutputManager: Valid output cell mask has " + std::to_string(Math::Bool::countTrue(validOutputCellMask_)) +
        " valid cells out of " + std::to_string(ctx_.simParam.numCells) + " total cells."
    );

    isInitialised_ = true;  // at this point, the important things in the output manager are init'd

    // iterate over the output configuration and prepare outputs
    for (const auto& outputNode : outputConfig) {
        std::string outputName = outputNode["Name"].as<std::string>();
        auto output = TypeFactory<AbstractOutput>::instance().create(outputName);
        output->initialise(outputDirectory_, outputName, outputNode, this, validOutputCellMask_,
            h_ctx_);
        outputs_.push_back(std::move(output));
    }
}

/*!
    @brief Requests an output writer based on the provided writer string

    @details
    Used by Output objects to get a pointer to the writer they should be using.

    @param writerString The string used to create the output writer instance. If empty, the default writer is used.
    @return Pointer to the requested output writer
*/
IOutputWriter* OutputManager::requestOutputWriter(const std::string& writerString) {
    ensureInitialised();

    // If no writer is set, then return the primary writer
    if (writerString.empty()) {
        return primaryWriter_;
    }

    // if the specific writer doesn't exist in the map, then request it and add it to the map
    if (writers_.find(writerString) == writers_.end()) {
        Logger::Log().logLine(LogLevel::Debug, "OutputManager: New output writer requested: " + writerString);
        writers_[writerString] = TypeFactory<IOutputWriter>::instance().create(writerString);
    }

    return writers_[writerString].get();  // Return the requested writer
}

/*!
    @brief Performs output processing for all registered outputs

    @details
    For each registered output, this calls their doProcessing() method as appropriate
*/
void OutputManager::doOutputProcessing() const {
    ensureInitialised();

    Logger::Log().logLine(LogLevel::Debug, "OutputManager: doOutputProcessing");

    for (const auto &output : outputs_) {
        output->doProcessing(ctx_);
    }
}

/*!
    @brief Attempts to perform output for this timestep

    @details
    Iterates over all registered outputs and verifies if they are due for output based on their dump interval. If they
    are, then perform the relevant output operation.

    @return True if any output was made this timestep, false otherwise.
*/
bool OutputManager::tryDoOutput() const {
    ensureInitialised();

    Logger::Log().logLine(LogLevel::Debug, "OutputManager: tryDoOutput");

    bool madeOutputs = false;  // flag to track if any output was made this timestep

    for (auto &output : outputs_) {
        if (output->shouldOutput(ctx_.simState.currentStep)) {
            // now, if this is the first output of timestep (ie, madeOutputs=false), then update host context
            if (!madeOutputs) {
                Logger::Log().logLine(LogLevel::Debug, "OutputManager: tryDoOutput: Updating host context for output");
                h_ctx_->deep_copy_from(ctx_);
            }

            Logger::Log().logLine(LogLevel::Debug, "OutputManager: tryDoOutput: Performing output for " + output->getOutputName());

            output->doOutput();
            madeOutputs = true;
        }
    }

    return madeOutputs;
}

/*!
    @brief Ensures that the output manager is initialised before performing any operations

    @details This function checks if the output manager is initialised, and throws an error if it is not.
*/
void OutputManager::ensureInitialised() const {
    if (!isInitialised_) {
        throw std::runtime_error("Output manager is not initialised");
    }
}
