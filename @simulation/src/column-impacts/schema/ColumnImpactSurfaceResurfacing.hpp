#pragma once

#include <span>

namespace derivean::simulation::columnImpacts {

// Physical per-column tectonic resurfacing, eruptive burial thickness, and aeolian abrasion diffusivity fed into
// impact catalog evolution.
struct ColumnImpactSurfaceResurfacing {
    std::span<const float> cellStepResurfacingFraction;
    std::span<const float> cellStepEruptiveBurialMeters;
    double aeolianCraterDiffusivitySquareMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::columnImpacts
