#include "AbstractOutput.h"
#include "Math/bool.h"
#include "Utils/get_sim_header.h"
#include "IO/Logger/Logger.h"

/*!
    @brief Initialises the output object ready for use

    @param outputFilePath The path to the output file (directory)
    @param outputName The name of the output file (without extension)
    @param config The YAML node that contains the configuration parameters for this output type (same level as the
    output name)
    @param outputRoot Pointer to the OutputManager that manages this output. Should just be passed as `this`
    @param validOutputCellMask A view of valid output cells (ones that aren't padding cells)
    @param h_ctx The host simulation context, used to get the simulation parameters and other necessary by the state.
*/
void AbstractOutput::initialise(const std::string& outputFilePath, const std::string& outputName,
                                const YAML::Node& config, OutputManager* outputRoot, hBoolView& validOutputCellMask,
                                HostSimContext* h_ctx) {
    Logger::Log().logLine(LogLevel::Debug, "AbstractOutput: Initialising output: " + outputName);
    h_ctx_ = h_ctx;  // store the host context pointer

    // Prepare output writer and read config
    outputWriter_ = outputRoot->requestOutputWriter();
    parseConfig(config, outputRoot);
    validOutputCellMask_ = validOutputCellMask;
    validOutputCellCount_ = Math::Bool::countTrue(validOutputCellMask_);  // count the number of valid output cells

    // Prepare the actual output file stream
    outputName_ = outputName;  // store the output name
    fullFilePath_ = outputFilePath + outputName_ + outputWriter_->getExtension();
    outputFile_.open(fullFilePath_, std::ios::out | std::ios::trunc); // open and overwrite

    writeHeader(); // write the header lines to the output file
}

/*!
    @brief Returns whether an output should be performed at the current simulation step.

    @param step The current simulation step number.
    @return True if the current step is a multiple of the dump interval, false otherwise.
*/
bool AbstractOutput::shouldOutput(size_t step) const {
    bool shouldOutput = (step % dumpInterval_ == 0);
    return shouldOutput;
}

/*!
    @brief Writes the header lines to the output file
    @param h_ctx The host simulation context, used to get the simulation parameters (maybe needed by header)
*/
void AbstractOutput::writeHeader() {
    std::stringstream headerStream; // Stream to build the header string

    headerStream << get_sim_header(true) << std::endl; // two newlines after last header lines
    headerStream << getOutputHeader();

    outputWriter_->writeHeader(outputFile_, headerStream.str());
}

/*!
    @brief Takes the input view and masks it based on the valid output cell mask, compacting it to remove padding cells.
    @param inputView The input view to mask and compact. This should be a 2D view of scalars. Must have equal dimension
   to the output mask.
    @return A new OutputView that contains only the valid output cells, compacted to remove padding cells.
*/
OutputView AbstractOutput::maskAndCompactOutput(const OutputView& inputView) {
    KOKKOS_ASSERT(("Input view must have the same number of rows as the valid output cell mask.",
            inputView.extent(0) == validOutputCellMask_.extent(0)));

    OutputView compactedView("MaskedOutput", validOutputCellCount_, inputView.extent(1));

    // iterate over the input view, copying only valid output cells
    size_t compactedIndex = 0; // Index in the compacted view
    for (size_t iIdx = 0; iIdx < inputView.extent(0); iIdx++) {
        if (!validOutputCellMask_(iIdx)) continue;  // skip padding cells

        // otherwise, copy the row to the compacted view
        for (size_t j = 0; j < inputView.extent(1); j++) {
            compactedView(compactedIndex, j) = inputView(iIdx, j);
        }
        compactedIndex++;  // increment the compacted index
    }

    return compactedView;
}

/*!
    @brief Calls the concrete and abstract config parsing functions.

    @param configNode The YAML node that contains the configuration parameters for this output type.
    @param outputRoot Pointer to the OutputManager that manages this output. Maybe needed to request a new output writer
*/
void AbstractOutput::parseConfig(const YAML::Node& configNode, OutputManager *outputRoot) {
    parseConcreteConfig(configNode, outputRoot);
    parseInitAbstract(configNode); // Call the virtual function to parse the abstract config
}

/*!
    @brief Parses the concrete configuration for the output type.

    @param configNode The YAML node that contains the configuration parameters for this output type (same level as `name` tag).
    @param outputRoot Pointer to the OutputManager that manages this output. Potentially needed to request a new output writer for the output
*/
void AbstractOutput::parseConcreteConfig(const YAML::Node& configNode, OutputManager* outputRoot) {
    if (configNode["Frequency"]) {
        // Read the dump interval from the config node
        dumpInterval_ = configNode["Frequency"].as<size_t>();
        if (dumpInterval_ == 0) {
            throw std::runtime_error("Output frequency cannot be zero.");
        }
    }
    if (configNode["Freq"]) {
        // Read the dump interval from the config node
        dumpInterval_ = configNode["Freq"].as<size_t>();
        if (dumpInterval_ == 0) {
            throw std::runtime_error("Output frequency cannot be zero.");
        }
    }

    // if a writer is specified, then request it from the output manager
    if (configNode["Writer"]) {
        std::string writerString = configNode["Writer"].as<std::string>();

        outputWriter_ = outputRoot->requestOutputWriter(writerString);
    }
}

/*!
    @brief Ends the output file stream and writes the footer if needed.
*/
void AbstractOutput::terminateFile() {
    outputWriter_->writeFooter(outputFile_);  // write footer per the writer type
    if (outputFile_.is_open()) {
        outputFile_.close();
    }
}
