#pragma once

#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::virtualShadowMaps {

// Matches Slang VirtualShadowMapUniforms (544 bytes, 34 x 16B std140) bit-for-bit across Metal, DXIL, and SPIR-V.
struct alignas(16) VirtualShadowMapUniforms {
    // xyz = cached light direction unit vector (toward light), w = activeLightSelector (0=none, 1=sun, 2=moon).
    glm::vec4 lightDirectionAndActiveSelector{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz = orthonormal light-right unit vector, w = levelZeroTexelSizeMeters (0.125 m).
    glm::vec4 lightRightAndLevelZeroTexelMeters{1.0f, 0.0f, 0.0f, virtualShadowLevelZeroTexelSizeMeters};
    // xyz = orthonormal light-up unit vector, w = cacheEpochOriginLightDepthMeters.
    glm::vec4 lightUpAndEpochOriginLightDepth{0.0f, 0.0f, 1.0f, 0.0f};
    // xyz = observerAnchorMeters, w = farHorizonFadeStartMeters (48000 m).
    glm::vec4 observerAnchorAndFadeStartMeters{0.0f, 0.0f, 0.0f, virtualShadowFarHorizonFadeStartMeters};
    // x = sunElevationFade [0..1], y = inversePhysicalAtlasResolution (1/4096),
    // z = levelZeroPageSizeMeters (16 m), w = farHorizonFadeEndMeters (60000 m).
    glm::vec4 sunElevationFadeAndFadeEndMeters{
        0.0f,
        1.0f / static_cast<float>(virtualShadowPhysicalAtlasResolutionTexels),
        virtualShadowLevelZeroPageSizeMeters,
        virtualShadowFarHorizonFadeEndMeters,
    };
    // Per clipmap level: xy = minimum global integer page coordinate (minPageX, minPageY), zw = reserved.
    std::array<glm::ivec4, virtualShadowClipmapLevelCount> clipmapMinimumPageAndReserved{};
    // Per clipmap level: x = pageWorldSizeMeters, y = texelWorldSizeMeters,
    // z = minimumLightDepthMeters, w = inverseDepthSpanMeters.
    std::array<glm::vec4, virtualShadowClipmapLevelCount> clipmapLevelMetrics{};
    // x = frameIndex, y = maxDirtyPagesThisFrame, z = fullInvalidateFlag, w = invalidationRegionCount.
    glm::uvec4 frameAndBudgetParameters{0U, virtualShadowProgressiveDirtyPageBudget, 0U, 0U};
    // Per spatial invalidation sphere: x = centerLightEastMeters, y = centerLightNorthMeters, z = radiusMeters, w = 0.
    std::array<glm::vec4, virtualShadowMaximumInvalidationRegions> invalidationLightSpheres{};
};

static_assert(sizeof(VirtualShadowMapUniforms) == 544U);

// Matches Slang VirtualShadowDirtyPageJob (48 bytes, 3 x 16B std140).
struct alignas(16) VirtualShadowDirtyPageJob {
    glm::vec4 pageLightOriginAndSizeMeters{};
    glm::vec4 depthRangeAndTilePixelOrigin{};
    glm::uvec4 physicalTileAndVirtualSlot{};
};

static_assert(sizeof(VirtualShadowDirtyPageJob) == 48U);

// Matches Slang VirtualShadowPatchPageDrawPair (8 bytes).
struct VirtualShadowPatchPageDrawPair {
    std::uint32_t leafPatchIndex = 0U;
    std::uint32_t dirtyPageJobIndex = 0U;
};

static_assert(sizeof(VirtualShadowPatchPageDrawPair) == 8U);

// Spatial world-region invalidation request in chart-anchor meters.
struct VirtualShadowInvalidationRegion {
    glm::vec3 centerAnchorMeters{0.0f, 0.0f, 0.0f};
    float radiusMeters = 0.0f;
};

} // namespace derivean::render::virtualShadowMaps
