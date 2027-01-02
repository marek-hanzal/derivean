#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricClouds {

// Per-frame uniforms controlling 2x2 Bayer temporal volumetric cloud raymarching, wind-drift + parallax reprojection,
// and variance-clipped history resolve.
// References: Bayer (1973); Schneider (2017, 2023 Nubis); Salvi (2016) (docs/credits.md).
struct alignas(16) VolumetricCloudTemporalUniforms {
    // x = fullLayerWidthPixels, y = fullLayerHeightPixels, z = subgridWidthPixels, w = subgridHeightPixels.
    glm::uvec4 layerAndQuarterDimensions{0U, 0U, 0U, 0U};
    // x = bayerOffsetX [0..1], y = bayerOffsetY [0..1], z = fullResolutionBootstrapFlag (0 or 1), w = frameIndex.
    glm::uvec4 bayerOffsetBootstrapAndFrameIndex{0U, 0U, 1U, 0U};
    // x = horizonScissorHeightPixels, y = temporalHistoryValidFlag (0 or 1), z = reprojectionBlendWeight,
    // w = staticPreserveGate (1.0 on stationary unchanged scene, 0.0 when moving/drifting/advecting).
    glm::vec4 scissorHistoryAndBlendParameters{0.0f, 0.0f, 0.90f, 0.0f};
    // Previous frame world-space sky camera basis for parallax-aware temporal ray reprojection:
    // .w channels pack: look.w = currentCloudWindDriftSeconds, right.w = deltaWindDriftAngleRadians,
    // up.w = enableTemporalStepJitterFlag (> 0.5 during motion/dynamic evolution), observer.w = reserved.
    glm::vec4 previousWorldLookAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 previousWorldRightAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 previousWorldUpAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 previousObserverPositionMetersAndReserved{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(VolumetricCloudTemporalUniforms) == 112U);
static_assert(alignof(VolumetricCloudTemporalUniforms) == 16U);

} // namespace derivean::render::volumetricClouds
