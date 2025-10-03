#include "AvSpeed.h"

#include <Math/vector.h>

void AvSpeed::doOutput() {
    OutputView outputData(
        "AvSpeed:OutputData", 1, 1
    );  // the 1x1 array (ie scalar) that will be given to the writer later
    Kokkos::deep_copy(outputData, 0.0); // initialise to zero

    // data we need to access - ignore padding cells!
    auto cVCM = Cabana::slice<CMem::VCM>(h_ctx_->cellList);
    for (size_t c = 0; c < cVCM.size(); ++c) {
        if (validOutputCellMask_(c) == false) continue; // skip padding cells
        scal3 vcm = {cVCM(c,0), cVCM(c,1), cVCM(c,2)};
        outputData(0, 0) += Math::Vec::norm(vcm);  // accumulate the speed
    }

    // Normalise
    outputData(0, 0) /= static_cast<scal>(validOutputCellCount_);

    // perform the actual writing
    outputWriter_->writeData(outputFile_, h_ctx_->simState.currentStep, h_ctx_->simState.simulationTime, outputData);
}

std::string AvSpeed::getOutputHeader() {
    return "AverageSpeed";
}
