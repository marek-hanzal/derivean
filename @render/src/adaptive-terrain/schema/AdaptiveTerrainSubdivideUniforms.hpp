#pragma once

#include <array>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::adaptiveTerrain {

// Matches Slang AdaptiveTerrainSubdivideUniforms (288 bytes, 18 x 16B std140).
struct alignas(16) AdaptiveTerrainSubdivideUniforms {
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::mat4 hiZViewProjection{1.0f};
    // xyz = eyeProjectedMeters, w = planetRadiusMeters.
    glm::vec4 eyeProjectedAndPlanetRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // x = focalLengthPixels, y = targetPatchPixels, z = shadowCasterKeepRadiusMeters, w = currentCapacity.
    glm::vec4 projectionAndErrorThresholds{1000.0f, 28.0f, 1200.0f, 0.0f};
    // x = observerChartEastMeters, y = observerChartSouthMeters, z = observerAltitudeMeters, w = reserved.
    glm::vec4 observerChartAndAltitude{0.0f, 0.0f, 0.0f, 0.0f};
    // x = passMode (0=seed, 1=subdivide/compact), y = currentLevel, z = maximumLevel, w = nextLevelCapacity.
    glm::uvec4 passModeLevelAndLimits{0U, 0U, 15U, 0U};
    // xyz = currentEyeProjectedMeters - hiZPreviousEyeProjectedMeters, w = hiZNearPlaneMeters.
    glm::vec4 hiZEyeDeltaAndNearPlaneMeters{0.0f, 0.0f, 0.0f, 0.1f};
    // xy = normalized viewport origin in Hi-Z texture, zw = normalized viewport scale in Hi-Z texture.
    glm::vec4 hiZViewportOriginAndScaleNormalized{0.0f, 0.0f, 1.0f, 1.0f};
    // x = hiZWidthPixels, y = hiZHeightPixels, z = hiZMipCount, w = hiZEnabled (0 or 1).
    glm::uvec4 hiZDimensionsAndEnabled{1U, 1U, 1U, 0U};
    // x = guardBandPixels, y = verticalMotionMarginMeters, z = depthBias, w = reserved.
    glm::vec4 hiZGuardBandAndMotionMargin{6.0f, 0.0f, 1.0e-4f, 0.0f};
};

static_assert(sizeof(AdaptiveTerrainSubdivideUniforms) == 288U && alignof(AdaptiveTerrainSubdivideUniforms) == 16U);

} // namespace derivean::render::adaptiveTerrain
