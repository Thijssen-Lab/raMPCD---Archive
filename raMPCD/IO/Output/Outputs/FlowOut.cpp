#include "FlowOut.h"

/*!
    @brief Performs the output for the flowout output type.
*/
void FlowOut::doOutput() {
    // make a mirror view and deep copy the cumulative flow sum to the host
    FlowView::HostMirror h_cumulativeFlowSum = Kokkos::create_mirror_view(d_cumulativeFlowSum_);
    Kokkos::deep_copy(h_cumulativeFlowSum, d_cumulativeFlowSum_);

    OutputView outputData("FlowOut:OutputData", h_ctx_->simParam.numCells, 6);

    // populate output data
    auto cXYZ = Cabana::slice<CMem::XYZ>(h_ctx_->cellList);
    for (size_t c = 0; c < cXYZ.size(); ++c) {
        outputData(c, 0) = cXYZ(c, 0);  // CellX
        outputData(c, 1) = cXYZ(c, 1);  // CellY
        outputData(c, 2) = cXYZ(c, 2);  // CellZ

        if (countSinceLastOutput_ == 0) {
            outputData(c, 3) = 0.0;  // FlowX
            outputData(c, 4) = 0.0;  // FlowY
            outputData(c, 5) = 0.0;  // FlowZ
            continue;  // avoid division by zero
        }

        outputData(c, 3) = h_cumulativeFlowSum(c, 0) / countSinceLastOutput_;  // FlowX
        outputData(c, 4) = h_cumulativeFlowSum(c, 1) / countSinceLastOutput_;  // FlowY
        outputData(c, 5) = h_cumulativeFlowSum(c, 2) / countSinceLastOutput_;  // FlowZ
    }

    // perform writing
    outputData = maskAndCompactOutput(outputData);  // compact mask for saving
    outputWriter_->writeData(outputFile_, h_ctx_->simState.currentStep, h_ctx_->simState.simulationTime, outputData);

    // reset the cumulative flow sum and count
    Kokkos::deep_copy(d_cumulativeFlowSum_, 0.0);  // reset cumulative flow sum to zero
    countSinceLastOutput_ = 0;  // reset the count since last output
}

/*!
    @brief Performs the per-timestep processing for the flowout output.

    @details
    Flowout outputs the time averaged velocity field, over a period of time corresponding to the dump interval. As such,
    the processing just adds each cell's velocity (including padding!) to an internal cumulative sum state.

    @param d_ctx The main (device) simulation context
*/
void FlowOut::doProcessing(SimContext<> d_ctx) {
    auto cVCM = Cabana::slice<CMem::VCM>(d_ctx.cellList);
    auto cumSumCopy = d_cumulativeFlowSum_;  // copy cumsum as hack to avoid compiler errors in cuda lol

    Kokkos::parallel_for(
        "FlowOut:doProcessing",
        Kokkos::RangePolicy<>(0, d_ctx.simParam.numCells),
        KOKKOS_LAMBDA (int cellIdx) {
            for (int i = 0; i < _3D; ++i) {
                cumSumCopy(cellIdx, i) = cVCM(cellIdx, i);
            }
        }
    );
    countSinceLastOutput_++;
}

/*!
    @brief Initialises the flowout state for output
    @param configNode The YAML node that contains the configuration parameters for this output type (unnecessary here)
*/
void FlowOut::parseInitAbstract(const YAML::Node& configNode) {
    d_cumulativeFlowSum_ = FlowView("CumulativeFlowSum", h_ctx_->simParam.numCells, 3);
}

/// @brief Returns the header string for the output file
std::string FlowOut::getOutputHeader() {
    return  "CellX\tCellY\tCellZ\tFlowX\tFlowY\tFlowZ";
}
