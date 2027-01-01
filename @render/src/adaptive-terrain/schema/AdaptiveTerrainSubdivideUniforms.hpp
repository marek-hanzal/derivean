#pragma once

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::adaptiveTerrain {

// Matches Slang AdaptiveTerrainSubdivideUniforms (160 bytes, 10 x 16B std140).
struct alignas(16) AdaptiveTerrainSubdivideUniforms {
    std::array<glm::vec4, 6U> frustumPlanes{};
    // xyz = eyeProjectedMeters, w = planetRadiusMeters.
    glm::vec4 eyeProjectedAndPlanetRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // x = focalLengthPixels, y = targetPatchPixels, z = shadowCasterKeepRadiusMeters, w = reserved.
    glm::vec4 projectionAndErrorThresholds{1000.0f, 28.0f, 1200.0f, 0.0f};
    // x = observerChartEastMeters, y = observerChartSouthMeters, z = observerAltitudeMeters, w = reserved.
    glm::vec4 observerChartAndAltitude{0.0f, 0.0f, 0.0f, 0.0f};
    // x = passMode (0=seed, 1=subdivide, 2=finalize), y = currentLevel, z = maximumLevel, w = nextLevelCapacity.
    glm::uvec4 passModeLevelAndLimits{0U, 0U, 15U, 0U};
};

static_assert(sizeof(AdaptiveTerrainSubdivideUniforms) == 160U && alignof(AdaptiveTerrainSubdivideUniforms) == 16U);

} // namespace derivean::render::adaptiveTerrain
