#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetCellUpdateUniforms {
    std::uint32_t cellCount = 0U;
    float stepDeltaSeconds = 0.016f;
    float turbulentDragCoefficient = 0.0025f;
    float inverseReferenceDensity = 1.0f / 2900.0f;
};

} // namespace derivean::render::simulation
