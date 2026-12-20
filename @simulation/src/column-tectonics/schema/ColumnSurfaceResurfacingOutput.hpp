#pragma once

#include <vector>

namespace derivean::simulation::columnTectonics {

// Per-column physical surface resurfacing and eruptive burial accumulated across all CFL substeps and subcycles of one
// tectonic step, consumed by columnImpacts for dt-independent crater survival without arbitrary crustAge cliffs.
struct ColumnSurfaceResurfacingOutput {
    std::vector<float> cellStepResurfacingFraction;
    std::vector<float> cellStepEruptiveBurialMeters;
};

} // namespace derivean::simulation::columnTectonics
