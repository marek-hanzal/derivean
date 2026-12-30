#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::application::catalog {

// Matches Slang CatalogTurntableFrameUniforms (256 bytes, 16 x 16B std140 aligned, zero bare float3).
struct alignas(16) CatalogTurntableFrameUniforms {
    glm::vec4 cameraOriginAndVerticalHalfTangent{0.0f, 3.0f, 8.0f, 0.3639702f};
    glm::vec4 cameraForwardAndExposureScale{0.0f, 0.0f, -1.0f, 0.94f};
    glm::vec4 cameraRightScaledAndAspectRatio{1.0f, 0.0f, 0.0f, 1.6f};
    glm::vec4 cameraUpScaledAndViewportHeightPixels{0.0f, 1.0f, 0.0f, 900.0f};
    glm::vec4 sunDirectionAndElevationSine{0.55f, 0.60f, 0.58f, 0.60f};
    glm::vec4 sunIrradianceOverPiAndWetness{1.15f, 1.12f, 1.06f, 0.0f};
    glm::vec4 skyZenithIrradianceAndPlinthRadius{0.24f, 0.31f, 0.44f, 6.0f};
    glm::vec4 skyHorizonIrradianceAndPlinthGridSpacing{0.34f, 0.35f, 0.38f, 1.0f};
    glm::vec4 groundBounceIrradianceAndReserved{0.11f, 0.10f, 0.09f, 0.0f};
    glm::vec4 specimenHalfExtentsAndDetailScale{3.0f, 3.0f, 3.0f, 1.0f};
    glm::vec4 specimenCenterOffsetAndBaseElevation{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 overrideLinearAlbedoAndRoughness{0.24f, 0.255f, 0.275f, 0.72f};
    glm::uvec4 specimenConfiguration{0U, 0U, 0U, 0U};
    glm::uvec4 surfaceGrid{0U, 0U, 4U, 0U};
    glm::vec4 weatheringAndHazeParameters{1.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 viewportOriginAndSizePixels{0.0f, 0.0f, 1140.0f, 900.0f};
};

static_assert(sizeof(CatalogTurntableFrameUniforms) == 256U && alignof(CatalogTurntableFrameUniforms) == 16U);
static_assert(offsetof(CatalogTurntableFrameUniforms, specimenConfiguration) == 192U);
static_assert(offsetof(CatalogTurntableFrameUniforms, viewportOriginAndSizePixels) == 240U);

} // namespace derivean::application::catalog
