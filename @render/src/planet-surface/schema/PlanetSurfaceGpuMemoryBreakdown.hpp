#pragma once

#include <cstddef>

namespace derivean::render::world {

// Exact tracked GPU buffer and texture allocation breakdown across every planetary surface sub-renderer.
struct PlanetSurfaceGpuMemoryBreakdown {
    std::size_t visibilityBufferBytes = 0U;
    std::size_t sparseSignedDistanceBytes = 0U;
    std::size_t liveMesoSurfaceTilePoolBytes = 0U;
    std::size_t adaptiveTerrainBytes = 0U;
    std::size_t gpuTerrainMeshletsBytes = 0U;
    std::size_t prismaticColumnMeshletsBytes = 0U;
    std::size_t gpuFluidBytes = 0U;
    std::size_t unifiedFluidBytes = 0U;
    std::size_t gpuSurfelsBytes = 0U;
    std::size_t proceduralPbrTextureCacheBytes = 0U;
    std::size_t temporalSuperResolutionBytes = 0U;
    std::size_t filmicPostProcessBytes = 0U;
    std::size_t contactShadowsBytes = 0U;
    std::size_t visibilityBitmaskOcclusionBytes = 0U;
    std::size_t radianceCascadesBytes = 0U;
    std::size_t surfaceLightingClipmapBytes = 0U;
    std::size_t planetSurfaceSkyBytes = 0U;
    std::size_t auroraAirglowBytes = 0U;
    std::size_t horizonPanoramaBytes = 0U;
    std::size_t atmosphereLookupBytes = 0U;
    std::size_t volumetricCloudNoiseBytes = 0U;
    std::size_t volumetricCloudAdvectionBytes = 0U;
    std::size_t terrainBounceRadianceMapBytes = 0U;
    std::size_t volumetricBeerShadowMapBytes = 0U;
    std::size_t oceanWaveFieldBytes = 0U;
    std::size_t dynamicSurfaceVoxelsBytes = 0U;
    std::size_t virtualShadowMapsBytes = 0U;
    std::size_t virtualTerrainTexturingBytes = 0U;
    std::size_t epipolarGodRaysBytes = 0U;
    std::size_t volumetricFogBytes = 0U;
    std::size_t renderGraphTransientPoolBytes = 0U;

    [[nodiscard]] constexpr std::size_t totalBytes() const noexcept {
        return visibilityBufferBytes + sparseSignedDistanceBytes + liveMesoSurfaceTilePoolBytes + adaptiveTerrainBytes +
               gpuTerrainMeshletsBytes + prismaticColumnMeshletsBytes + gpuFluidBytes + unifiedFluidBytes +
               gpuSurfelsBytes + proceduralPbrTextureCacheBytes + temporalSuperResolutionBytes +
               filmicPostProcessBytes + contactShadowsBytes + visibilityBitmaskOcclusionBytes + radianceCascadesBytes +
               surfaceLightingClipmapBytes + planetSurfaceSkyBytes + auroraAirglowBytes + horizonPanoramaBytes +
               atmosphereLookupBytes + volumetricCloudNoiseBytes + volumetricCloudAdvectionBytes +
               terrainBounceRadianceMapBytes + volumetricBeerShadowMapBytes + oceanWaveFieldBytes +
               dynamicSurfaceVoxelsBytes + virtualShadowMapsBytes + virtualTerrainTexturingBytes +
               epipolarGodRaysBytes + volumetricFogBytes + renderGraphTransientPoolBytes;
    }
};

} // namespace derivean::render::world
