#pragma once

#include "terrain-bounce/schema/TerrainBounceUniforms.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::horizonPanorama {

// Matches Slang HorizonPanoramaUpdateUniforms in HorizonPanoramaShared.slang (176 bytes, 11 x 16B std140).
struct alignas(16) HorizonPanoramaUpdateUniforms {
    glm::vec4 basisEastAndMinimumElevationRadians{1.0f, 0.0f, 0.0f, -0.35f};
    glm::vec4 basisUpAndMaximumElevationRadians{0.0f, 1.0f, 0.0f, 0.28f};
    glm::vec4 basisSouthAndInverseElevationSpan{0.0f, 0.0f, 1.0f, 1.5873f};
    glm::vec4 observerChartAndDistanceRangeMeters{0.0f, 0.0f, 44'000.0f, 250'000.0f};
    glm::vec4 eyeProjectedAndPlanetRadiusMeters{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::vec4 observerFromCenterAndFadeStartMeters{0.0f, 6'371'000.0f, 0.0f, 230'000.0f};
    glm::uvec4 sliceColumnRangeAndDimensions{0U, 0U, 2048U, 192U};
    terrainBounce::TerrainBounceSamplingUniforms terrainBounce{};
};

// Matches Slang HorizonPanoramaCompositeUniforms in HorizonPanoramaShared.slang (96 bytes, 6 x 16B std140).
struct alignas(16) HorizonPanoramaCompositeUniforms {
    glm::vec4 basisEastAndMinimumElevationRadians{1.0f, 0.0f, 0.0f, -0.35f};
    glm::vec4 basisUpAndMaximumElevationRadians{0.0f, 1.0f, 0.0f, 0.28f};
    glm::vec4 basisSouthAndInverseElevationSpan{0.0f, 0.0f, 1.0f, 1.5873f};
    glm::vec4 blendRangeAndFadeMeters{45'000.0f, 55'000.0f, 230'000.0f, 250'000.0f};
    glm::vec4 cameraLookAndFlags{0.0f, 0.0f, -1.0f, 0.0f};
    glm::uvec4 panoramaDimensionsAndReserved{2048U, 192U, 0U, 0U};
};

static_assert(sizeof(HorizonPanoramaUpdateUniforms) == 176U && alignof(HorizonPanoramaUpdateUniforms) == 16U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, basisUpAndMaximumElevationRadians) == 16U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, basisSouthAndInverseElevationSpan) == 32U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, observerChartAndDistanceRangeMeters) == 48U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, eyeProjectedAndPlanetRadiusMeters) == 64U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, observerFromCenterAndFadeStartMeters) == 80U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, sliceColumnRangeAndDimensions) == 96U);
static_assert(offsetof(HorizonPanoramaUpdateUniforms, terrainBounce) == 112U);

static_assert(sizeof(HorizonPanoramaCompositeUniforms) == 96U && alignof(HorizonPanoramaCompositeUniforms) == 16U);
static_assert(offsetof(HorizonPanoramaCompositeUniforms, basisUpAndMaximumElevationRadians) == 16U);
static_assert(offsetof(HorizonPanoramaCompositeUniforms, basisSouthAndInverseElevationSpan) == 32U);
static_assert(offsetof(HorizonPanoramaCompositeUniforms, blendRangeAndFadeMeters) == 48U);
static_assert(offsetof(HorizonPanoramaCompositeUniforms, cameraLookAndFlags) == 64U);
static_assert(offsetof(HorizonPanoramaCompositeUniforms, panoramaDimensionsAndReserved) == 80U);

} // namespace derivean::render::horizonPanorama
