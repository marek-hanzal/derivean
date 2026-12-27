#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

inline constexpr device::ShaderLoadSpecification volumetricTerrainVertexSpecification{
    .resourcePath = "shader/planet-surface/VolumetricTerrain.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 2U,
};

inline constexpr device::ShaderLoadSpecification volumetricTerrainFragmentSpecification{
    .resourcePath = "shader/planet-surface/VolumetricTerrain.frag",
    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    .samplerCount = 12U,
    .uniformBufferCount = 3U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricTerrainOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-volumetric-terrain-depth-write",
                                               requestedColorFormat, volumetricTerrainVertexSpecification,
                                               volumetricTerrainFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
                                               SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricTerrainDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, SurfaceDepthPassMode depthPassMode) {
    return acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-volumetric-terrain",
                                           volumetricTerrainVertexSpecification, depthPassMode, SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::world
