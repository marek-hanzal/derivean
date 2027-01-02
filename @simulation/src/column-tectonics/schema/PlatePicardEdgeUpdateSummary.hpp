#pragma once

#include <cstddef>

namespace derivean::simulation::columnTectonics {

// Chunk-reduced diagnostics returned by one visco-plastic Picard edge rheology evaluation pass.
struct PlatePicardEdgeUpdateSummary {
    double globalMaximumLogChange = 0.0;
    double rootMeanSquareLogChange = 0.0;
    std::size_t unconvergedEdgeCount = 0U;
    std::size_t shiftedEdgeCount = 0U;
    std::size_t topologyShiftedEdgeCount = 0U;
    std::size_t topologyRupturedEdgeCount = 0U;
    double maximumTensileStressPascals = 0.0;
    bool stabilizationWeightsChanged = false;
};

} // namespace derivean::simulation::columnTectonics
