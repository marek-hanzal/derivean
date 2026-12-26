#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Uniform payload for the half-resolution horizon-based screen-space ambient occlusion compute pass.
struct alignas(16) ScreenSpaceOcclusionComputeUniforms {
    // xy = viewportOriginPixels, zw = inverseViewportSizePixels.
    glm::vec4 viewportOriginAndInverseSize{0.0f, 0.0f, 1.0f, 1.0f};
    // xy = depthTargetSizePixels, zw = inverseDepthTargetSizePixels.
    glm::vec4 depthTargetSizeAndInverseSize{1.0f, 1.0f, 1.0f, 1.0f};
    // x = tangentHalfHorizontalFieldOfView, y = tangentHalfVerticalFieldOfView, z = nearPlaneMeters, w =
    // farPlaneMeters.
    glm::vec4 projectionTangentsAndPlanes{1.0f, 1.0f, 0.06f, 1000000.0f};
    // x = worldRadiusMeters, y = minimumScreenRadiusPixels, z = maximumScreenRadiusPixels, w = viewportHeightPixels.
    glm::vec4 radiusAndScreenLimits{1.6f, 4.0f, 48.0f, 720.0f};
    // x = distanceFadeStartMeters, y = distanceFadeEndMeters, z = reservedZero, w = reservedOne.
    glm::vec4 distanceFadeBoundsAndReserved{120.0f, 180.0f, 0.0f, 0.0f};
    // xy = halfResolutionDimensionsPixels, zw = reserved.
    glm::uvec4 halfResolutionDimensions{1U, 1U, 0U, 0U};
};

static_assert(sizeof(ScreenSpaceOcclusionComputeUniforms) == 96U);

} // namespace derivean::render::world
