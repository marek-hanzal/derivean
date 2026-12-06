#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct RadiativeJumpUniforms {
    std::uint32_t elementCount = 0U;
    float jumpDeltaSeconds = 0.0f;
    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float thermalMixedLayerReferenceDepthMeters = 2000.0f;

    // xyz = ECEF sunDirectionUnit (midpoint), w = mid-interval solarConstant [W/m^2].
    glm::vec4 sunDirectionAndSolarConstant{1.0f, 0.0f, 0.0f, 0.0f};
    // Continuous phase-aware sunlit arc parameters (#80):
    // x = wrappedStartSubsolarWestRad [-pi, pi], y = fullSolarDayCount, z = remainderDeltaH [0, 2pi), w = totalDeltaH.
    glm::vec4 solarArcPhaseParameters{0.0f, 0.0f, 0.0f, 0.0f};
    // x = midDeclinationRad, y = sin(midDeclination), z = cos(midDeclination), w = reserved.
    glm::vec4 solarArcGeometryParameters{0.0f, 0.0f, 1.0f, 0.0f};
    // xyz = landed anchor unit normal (for SurfaceRadiativeJump), w = reserved.
    glm::vec4 surfaceAnchorDirection{0.0f, 1.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation
