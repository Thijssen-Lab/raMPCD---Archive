#include "VelOut.h"

/// @brief Performs the actual output of the cell velocities to a file
void VelOut::doOutput() {
    OutputView outputData(
        "VelOut:OutputData", h_ctx_->simParam.numCells, 6
    );  // the Nx6 array that will be given to the writer later

    // data we need to access
    auto cXYZ = Cabana::slice<CMem::XYZ>(h_ctx_->cellList);
    auto cVCM = Cabana::slice<CMem::VCM>(h_ctx_->cellList);

    // populate the output data
    for (size_t c = 0; c < cXYZ.size(); ++c) {
        outputData(c, 0) = cXYZ(c, 0);  // CellX
        outputData(c, 1) = cXYZ(c, 1);  // CellY
        outputData(c, 2) = cXYZ(c, 2);  // CellZ
        outputData(c, 3) = cVCM(c, 0);  // VelX
        outputData(c, 4) = cVCM(c, 1);  // VelY
        outputData(c, 5) = cVCM(c, 2);  // VelZ
    }

    // perform the actual writing
    outputData = maskAndCompactOutput(outputData);  // compact mask for saving
    outputWriter_->writeData(outputFile_, h_ctx_->simState.currentStep, h_ctx_->simState.simulationTime, outputData);
}

/// @brief Returns the header string for the output file
std::string VelOut::getOutputHeader() {
    return  "CellX\tCellY\tCellZ\tVelX\tVelY\tVelZ";
}

