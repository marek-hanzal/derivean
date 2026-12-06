#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct PlanetCellUpdateUniforms {
    std::uint32_t cellCount = 0U;
    float stepDeltaSeconds = 0.016f;
    float gravityMetersPerSecondSquared = 9.80665f;
    float minimumTurbulentDragCoefficient = 0.0025f;

    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float radiativeCoolingEnabledFlag = 1.0f;
    float coriolisSpinAngularVelocityRadiansPerSecond = 0.0f;
    float reservedPadding1 = 0.0f;

    // xyz = authoritative ECEF sunDirectionUnit, w = current solarConstant [W/m^2] (0 if solar disabled).
    glm::vec4 sunDirectionAndSolarConstant{1.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation
