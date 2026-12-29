#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "surface-volumetric-terrain/fn/AcquireVolumetricTerrainPipelines.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::terrainTileManager {

inline constexpr device::ShaderLoadSpecification cdlodTerrainVertexSpecification{
    .resourcePath = "shader/terrain-tile/CdlodTerrain.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 2U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireCdlodTerrainOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat, bool reusePrepassDepth) {
    return world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice,
        reusePrepassDepth ? "terrain-tile-cdlod-opaque-depth-equal" : "terrain-tile-cdlod-opaque-depth-write",
        requestedColorFormat, cdlodTerrainVertexSpecification, world::volumetricTerrainFragmentSpecification,
        !reusePrepassDepth, reusePrepassDepth ? SDL_GPU_COMPAREOP_EQUAL : SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireCdlodTerrainDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, world::SurfaceDepthPassMode depthPassMode) {
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "terrain-tile-cdlod", cdlodTerrainVertexSpecification,
                                                  depthPassMode, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricTerrainPrepassEqualPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-volumetric-terrain-depth-equal",
                                                      requestedColorFormat, world::volumetricTerrainVertexSpecification,
                                                      world::volumetricTerrainFragmentSpecification, false,
                                                      SDL_GPU_COMPAREOP_EQUAL, SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::terrainTileManager
