// Shared std140 structures and constants for the 64x64 Terrain-to-Cloud Bounce Radiance Map ("Ice Blink" over snow/ice,
// golden-sand glow over desert, dark slate over ocean, and fiery red glow over active lava/fissures — 100% data-driven).
// References: Warren (2019); Hudson & Warren (2007); Key et al. (2001); Malinka et al. (2016) (docs/credits.md).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

static const uint terrainBounceMapResolutionTexels = 64u;
static const uint terrainBounceMapThreadGroupSize = 8u;
static const uint terrainBounceMaximumThermalPlumes = 8u;

struct TerrainBounceSamplingUniforms {
    float4 originChartAndInverseExtentMeters;
    float4 chartEastWorldAndBounceScale;
    float4 chartSouthWorldAndCloudAlbedo;
    float4 fallbackBounceRadianceAndCloudBaseMeters;
};

struct TerrainBounceBakeUniforms {
    float4 originChartAndTexelSpacingMeters;
    float4 diffuseSkyIrradianceAndCloudBaseAlbedo;
    float4 planetaryThermalFallbackAndCloudShadowScale;
    float4 plumeCountClipmapAndPlanetRadius;
    float4 thermalPlumeChartCenterAndRadius[terrainBounceMaximumThermalPlumes];
    float4 thermalPlumeEmissionRadiance[terrainBounceMaximumThermalPlumes];
    SurfaceClipmapUniforms surfaceClipmap;
};

TerrainBounceSamplingUniforms makeInactiveTerrainBounceSamplingUniforms() {
    TerrainBounceSamplingUniforms uniforms;
    uniforms.originChartAndInverseExtentMeters = float4(0.0, 0.0, 0.0, 0.0);
    uniforms.chartEastWorldAndBounceScale = float4(1.0, 0.0, 0.0, 0.0);
    uniforms.chartSouthWorldAndCloudAlbedo = float4(0.0, 0.0, 1.0, 0.0);
    uniforms.fallbackBounceRadianceAndCloudBaseMeters = float4(0.0, 0.0, 0.0, 1800.0);
    return uniforms;
}
