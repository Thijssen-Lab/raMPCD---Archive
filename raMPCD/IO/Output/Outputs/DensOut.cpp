#include "DensOut.h"

#include <Math/bool.h>

/// @brief Performs the actual output of the cell velocities to a file
void DensOut::doOutput() {
    size_t specCount = h_ctx_->simParam.numSpecies;
    OutputView outputData(
        "DensOut:OutputData", h_ctx_->simParam.numCells, 4+specCount
    );  // the Nx(4+specCount) array that will be given to the writer later

    // data we need to access:
    auto cXYZ = Cabana::slice<CMem::XYZ>(h_ctx_->cellList);  // cell positions
    auto cPop = Cabana::slice<CMem::Pop>(h_ctx_->cellList);  // cell populations
    auto cPartStart = Cabana::slice<CMem::PartStart>(h_ctx_->cellList);  // cell particle start indices
    auto pSpecies = Cabana::slice<PMem::Spec>(h_ctx_->particleList);  // particle species

    // populate the output data
    for (size_t c = 0; c < cXYZ.size(); ++c) {
        // populate trivial output data first
        outputData(c, 0) = static_cast<scal>(cXYZ(c, 0));  // CellX
        outputData(c, 1) = static_cast<scal>(cXYZ(c, 1));  // CellY
        outputData(c, 2) = static_cast<scal>(cXYZ(c, 2));  // CellZ
        outputData(c, 3) = static_cast<scal>(cPop(c));  // Total population
        // initialise species populations to 0
        for (size_t s = 0; s < specCount; ++s) outputData(c, 4 + s) = 0.0;

        // now iterate over the particles in this cell and add to the species populations
        for (size_t p = cPartStart(c); p < cPartStart(c) + cPop(c); ++p) {
            size_t speciesIndex = pSpecies(p);
            outputData(c, 4 + speciesIndex) += 1.0;  // increment the species population
        }
    }

    outputData = maskAndCompactOutput(outputData);  // compact mask for saving
    outputWriter_->writeData(outputFile_, h_ctx_->simState.currentStep, h_ctx_->simState.simulationTime, outputData);
}

/// @brief Returns the header string for the output file
std::string DensOut::getOutputHeader() {
    std::stringstream ss;

    ss << "CellX\tCellY\tCellZ\tTotalPop\t";

    for (size_t i = 0; i < h_ctx_->simParam.numSpecies; ++i) {
        ss << "PopSpec" << std::to_string(i) << "\t";
    }
    return ss.str();
}