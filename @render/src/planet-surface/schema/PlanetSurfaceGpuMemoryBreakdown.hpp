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
    std::size_t gpuSurfelsBytes = 0U;
    std::size_t proceduralPbrTextureCacheBytes = 0U;
    std::size_t cascadeShadowsBytes = 0U;
    std::size_t screenSpaceOcclusionBytes = 0U;
    std::size_t sdfGlobalIlluminationBytes = 0U;
    std::size_t temporalAntialiasingBytes = 0U;
    std::size_t hdrBloomBytes = 0U;
    std::size_t surfaceLightingClipmapBytes = 0U;
    std::size_t planetSurfaceSkyBytes = 0U;
    std::size_t atmosphereLookupBytes = 0U;
    std::size_t volumetricCloudNoiseBytes = 0U;
    std::size_t oceanWaveFieldBytes = 0U;
    std::size_t dynamicSurfaceVoxelsBytes = 0U;

    [[nodiscard]] constexpr std::size_t totalBytes() const noexcept {
        return visibilityBufferBytes + sparseSignedDistanceBytes + liveMesoSurfaceTilePoolBytes + adaptiveTerrainBytes +
               gpuTerrainMeshletsBytes + prismaticColumnMeshletsBytes + gpuFluidBytes + gpuSurfelsBytes +
               proceduralPbrTextureCacheBytes + cascadeShadowsBytes + screenSpaceOcclusionBytes +
               sdfGlobalIlluminationBytes + temporalAntialiasingBytes + hdrBloomBytes + surfaceLightingClipmapBytes +
               planetSurfaceSkyBytes + atmosphereLookupBytes + volumetricCloudNoiseBytes + oceanWaveFieldBytes +
               dynamicSurfaceVoxelsBytes;
    }
};

} // namespace derivean::render::world
