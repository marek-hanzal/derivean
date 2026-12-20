#pragma once

#include <span>

namespace derivean::simulation::columnImpacts {

// Physical per-column tectonic resurfacing fraction and eruptive burial thickness fed into impact catalog evolution.
struct ColumnImpactSurfaceResurfacing {
    std::span<const float> cellStepResurfacingFraction;
    std::span<const float> cellStepEruptiveBurialMeters;
};

} // namespace derivean::simulation::columnImpacts
