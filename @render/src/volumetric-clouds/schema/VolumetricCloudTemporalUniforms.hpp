#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricClouds {

// Per-frame uniforms controlling 4x4 Bayer quarter-resolution volumetric cloud raymarching and temporal reprojection.
// References: Bayer (1973); Schneider (2017, 2023 Nubis) (docs/credits.md).
struct alignas(16) VolumetricCloudTemporalUniforms {
    // x = fullLayerWidthPixels, y = fullLayerHeightPixels, z = quarterWidthPixels, w = quarterHeightPixels.
    glm::uvec4 layerAndQuarterDimensions{0U, 0U, 0U, 0U};
    // x = bayerOffsetX [0..3], y = bayerOffsetY [0..3], z = fullResolutionBootstrapFlag (0 or 1), w = frameIndex.
    glm::uvec4 bayerOffsetBootstrapAndFrameIndex{0U, 0U, 1U, 0U};
    // x = horizonScissorHeightPixels, y = temporalHistoryValidFlag (0 or 1), z = reprojectionBlendWeight, w = reserved.
    glm::vec4 scissorHistoryAndBlendParameters{0.0f, 0.0f, 0.92f, 0.0f};
    // Previous frame world-space sky camera basis for parallax-aware temporal ray reprojection:
    glm::vec4 previousWorldLookAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 previousWorldRightAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 previousWorldUpAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 previousObserverPositionMetersAndReserved{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(VolumetricCloudTemporalUniforms) == 112U);
static_assert(alignof(VolumetricCloudTemporalUniforms) == 16U);

} // namespace derivean::render::volumetricClouds
