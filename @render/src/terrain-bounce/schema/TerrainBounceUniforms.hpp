#pragma once

#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "terrain-bounce/constant/TerrainBounceConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::terrainBounce {

// Compact 64-byte sampling header consumed by volumetric cloud and fog shaders to project planetary world coordinates
// directly into the 64x64 Terrain-to-Cloud Bounce Radiance Map (zero biome branches; Ice Blink / desert / ocean /
// lava).
struct alignas(16) TerrainBounceSamplingUniforms {
    // xy = minimum chart (east, south) meters of texel (0,0), z = inverseFullExtentPerMeter, w = activeFlag (> 0.5).
    glm::vec4 originChartAndInverseExtentMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = planetary world unit axis matching chart +East, w = cloudBaseBounceScale [0..1].
    glm::vec4 chartEastWorldAndBounceScale{1.0f, 0.0f, 0.0f, 0.0f};
    // xyz = planetary world unit axis matching chart +South, w = effectiveCloudBaseAlbedo [0..0.85].
    glm::vec4 chartSouthWorldAndCloudAlbedo{0.0f, 0.0f, 1.0f, 0.0f};
    // xyz = planetary fallback diffuse ground bounce radiance (outside +/-32.7 km map), w = cloudBaseAltitudeMeters.
    glm::vec4 fallbackBounceRadianceAndCloudBaseMeters{0.0f, 0.0f, 0.0f, 1800.0f};
};

static_assert(sizeof(TerrainBounceSamplingUniforms) == 64U);
static_assert(alignof(TerrainBounceSamplingUniforms) == 16U);

// Per-frame compute uniform block driving BakeTerrainBounceRadianceMap.comp.slang.
struct alignas(16) TerrainBounceBakeUniforms {
    // xy = minimum chart (east, south) meters, z = texelSpacingMeters (1024 m), w = activeFlag (> 0.5).
    glm::vec4 originChartAndTexelSpacingMeters{0.0f, 0.0f, terrainBounceTexelSpacingMeters, 0.0f};
    // xyz = Eddington diffuse sky irradiance transmitted to ground under clouds, w = effectiveCloudBaseAlbedo.
    glm::vec4 diffuseSkyIrradianceAndCloudBaseAlbedo{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = planetary lower thermal radiance fallback, w = directCloudShadowScale [0..1].
    glm::vec4 planetaryThermalFallbackAndCloudShadowScale{0.0f, 0.0f, 0.0f, 1.0f};
    // x = activeThermalPlumeCount, y = clipmapHasBakedLightingFlag, z = planetRadiusMeters, w = reserved.
    glm::vec4 plumeCountClipmapAndPlanetRadius{0.0f, 0.0f, 6'371'000.0f, 0.0f};
    // Up to 8 brightest active thermal plumes (lava fissures / bolide impact plumes):
    // xy = chart (east, south) meters, z = thermalFootprintRadiusMeters, w = unused.
    std::array<glm::vec4, terrainBounceMaximumThermalPlumes> thermalPlumeChartCenterAndRadius{};
    // rgb = linear HDR upward thermal emission radiance [W-equivalent display linear], w = unused.
    std::array<glm::vec4, terrainBounceMaximumThermalPlumes> thermalPlumeEmissionRadiance{};
    world::SurfaceClipmapUniforms surfaceClipmap{};
};

static_assert(sizeof(TerrainBounceBakeUniforms) % 16U == 0U);
static_assert(alignof(TerrainBounceBakeUniforms) == 16U);

} // namespace derivean::render::terrainBounce
