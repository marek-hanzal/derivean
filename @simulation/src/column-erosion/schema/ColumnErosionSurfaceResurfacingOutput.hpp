#pragma once

#include <vector>

namespace derivean::simulation::columnErosion {

// Per-column physical surface rock denudation depth [m] and deposited sediment burial thickness [m] accumulated across
// fluvial, glacial, and coastal passes of one erosion step for causal impact-crater degradation and burial.
struct ColumnErosionSurfaceResurfacingOutput {
    std::vector<float> cellStepErodedRockDepthMeters;
    std::vector<float> cellStepSedimentBurialMeters;
};

} // namespace derivean::simulation::columnErosion
