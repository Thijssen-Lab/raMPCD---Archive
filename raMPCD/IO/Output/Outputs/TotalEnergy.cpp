#include "TotalEnergy.h"

#include "Math/vector.h"

void TotalEnergy::doOutput() {
    OutputView outputData(
        "TotalEnergy:OutputData", 1, 1
    );  // the 1x1 array (ie scalar) that will be given to the writer later
    Kokkos::deep_copy(outputData, 0.0); // initialise to zero

    // data to access
    auto cVCM = Cabana::slice<CMem::VCM>(h_ctx_->cellList);
    auto cMass = Cabana::slice<CMem::M>(h_ctx_->cellList);
    for (size_t c = 0; c < cVCM.size(); ++c) {
        scal3 vcm = {cVCM(c,0), cVCM(c,1), cVCM(c,2)};
        scal mass = cMass(c);
        outputData(0, 0) += 0.5 * mass * Math::Vec::dotprod(vcm, vcm);  // accumulate kinetic energy
    }

    // perform the actual writing
    outputWriter_->writeData(outputFile_, h_ctx_->simState.currentStep, h_ctx_->simState.simulationTime, outputData);
}

std::string TotalEnergy::getOutputHeader() {
    return "TotalEnergy";
}
