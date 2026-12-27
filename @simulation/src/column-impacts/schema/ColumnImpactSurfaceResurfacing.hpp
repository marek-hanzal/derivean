#pragma once

#include <span>

namespace derivean::simulation::columnImpacts {

// Physical per-column tectonic resurfacing, eruptive/sedimentary burial thickness, fluvial/glacial/coastal bedrock
// denudation depth, and aeolian abrasion diffusivity fed into impact catalog evolution.
struct ColumnImpactSurfaceResurfacing {
    std::span<const float> cellStepResurfacingFraction;
    std::span<const float> cellStepEruptiveBurialMeters;
    std::span<const float> cellStepErodedRockDepthMeters;
    std::span<const float> cellStepSedimentBurialMeters;
    double aeolianCraterDiffusivitySquareMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::columnImpacts
