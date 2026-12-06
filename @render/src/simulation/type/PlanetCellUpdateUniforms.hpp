#pragma once

#include <cstdint>

namespace derivean::render::simulation {

struct PlanetCellUpdateUniforms {
    std::uint32_t cellCount = 0U;
    float stepDeltaSeconds = 0.016f;
    float gravityMetersPerSecondSquared = 9.80665f;
    float minimumTurbulentDragCoefficient = 0.0025f;
    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float radiativeCoolingEnabledFlag = 1.0f;
    float reservedPadding0 = 0.0f;
    float reservedPadding1 = 0.0f;
};

} // namespace derivean::render::simulation
