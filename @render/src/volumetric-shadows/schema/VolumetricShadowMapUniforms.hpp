#pragma once

#include "volumetric-clouds/schema/VolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricShadows {

// Self-describing 256-byte header stored at byte offset [0..255] of the 2-channel Beer Shadow Map storage buffer so
// every shader stage (deferred terrain, translucent fluid, epipolar god rays, clipmap GI, plumes, and multi-layer
// clouds) reads light-space transforms, overcast diffuse transmission, and packed half2 Beer texels from ONE binding.
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020) (docs/credits.md).
struct alignas(16) VolumetricBeerShadowHeader {
    // xyz = lightRightWorldUnit, w = cascadeZeroHalfExtentMeters (4096 m).
    glm::vec4 lightRightWorldAndCascadeZeroHalfExtent{1.0f, 0.0f, 0.0f,
                                                      volumetricBeerShadowCascadeZeroHalfExtentMeters};
    // xyz = lightUpWorldUnit, w = cascadeOneHalfExtentMeters (48000 m).
    glm::vec4 lightUpWorldAndCascadeOneHalfExtent{0.0f, 0.0f, 1.0f, volumetricBeerShadowCascadeOneHalfExtentMeters};
    // xyz = lightDirectionWorldUnit (toward Sun), w = activeFlag (> 0.5 active; 0.0 in vacuum/clay/clear).
    glm::vec4 lightDirectionWorldAndActiveFlag{0.0f, 1.0f, 0.0f, 0.0f};
    // xy = snappedCascadeZeroOriginMeters, z = lightDepthOriginMeters, w = effectiveShadowSpanMeters.
    glm::vec4 cascadeZeroOriginAndSpanMeters{0.0f, 0.0f, 0.0f, 2400.0f};
    // xy = snappedCascadeOneOriginMeters, z = meanRegionalOpticalDepth, w = eddingtonDiffuseTransmission [0..1].
    glm::vec4 cascadeOneOriginAndOvercastMetrics{0.0f, 0.0f, 0.0f, 1.0f};
    // xyz = chartEastWorldUnit, w = planetRadiusMeters.
    glm::vec4 chartEastWorldAndPlanetRadius{1.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = chartUpWorldUnit, w = cloudBaseAltitudeMeters.
    glm::vec4 chartUpWorldAndCloudBaseAltitude{0.0f, 1.0f, 0.0f, 1800.0f};
    // xyz = chartSouthWorldUnit, w = cloudTopAltitudeMeters.
    glm::vec4 chartSouthWorldAndCloudTopAltitude{0.0f, 0.0f, 1.0f, 4200.0f};
    // xyz = observerWorldPositionMeters, w = cloudCoverage [0..1].
    glm::vec4 observerWorldPositionAndCloudCoverage{0.0f, 6'371'000.0f, 0.0f, 0.0f};
    // xyz = localObserverChartMeters (eyeMeters + (0, R, 0)), w = activePlumeCount.
    glm::vec4 localObserverChartAndPlumeCount{0.0f, 6'371'000.0f, 0.0f, 0.0f};
    // xyz = observerZoneMeanTerrainBounceRadianceRgb (valley haze coupling), w = meanSurfaceAlbedoLuminance.
    glm::vec4 terrainBounceMeanRadianceAndAlbedo{0.0f, 0.0f, 0.0f, 0.16f};
    // Reserved 16-byte aligned slots keeping header strictly 256 bytes (64 uint32 words).
    std::array<glm::vec4, 5U> reservedHeaderPadding{};
};

static_assert(sizeof(VolumetricBeerShadowHeader) == volumetricBeerShadowHeaderWordCount * sizeof(std::uint32_t));
static_assert(alignof(VolumetricBeerShadowHeader) == 16U);

// Compute uniform payload uploaded to BakeVolumetricBeerShadowMap.comp.slang.
struct alignas(16) VolumetricBeerShadowBakeUniforms {
    VolumetricBeerShadowHeader header{};
    world::AtmosphericOpticalUniforms atmosphericOptics{};
    volumetricClouds::VolumetricCloudAdvectionSamplingUniforms advectionSampling{};
    // Packed active VolumetricPlume instances (up to 16 plumes x 7 vec4 words matching VolumetricPlumeRenderer).
    std::array<glm::vec4, volumetricBeerShadowMaximumPlumes * volumetricBeerShadowWordsPerPlume> packedPlumeWords{};
};

static_assert(sizeof(VolumetricBeerShadowBakeUniforms) % 16U == 0U);
static_assert(alignof(VolumetricBeerShadowBakeUniforms) == 16U);

} // namespace derivean::render::volumetricShadows
