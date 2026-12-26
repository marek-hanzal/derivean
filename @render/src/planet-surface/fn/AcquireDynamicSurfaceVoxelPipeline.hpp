#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

struct alignas(16) DynamicSurfaceVoxelBatchUniforms {
    std::uint32_t firstInstanceOffset = 0U;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
    std::uint32_t reservedTwo = 0U;
};

static_assert(sizeof(DynamicSurfaceVoxelBatchUniforms) == 16U);

inline constexpr device::ShaderLoadSpecification dynamicSurfaceVoxelVertexSpecification{
    .resourcePath = "shader/planet-surface/DynamicSurfaceVoxel.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 2U,
    .uniformBufferCount = 2U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireDynamicSurfaceVoxelPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/DynamicSurfaceVoxel.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 2U,
        .uniformBufferCount = 2U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-dynamic-voxels", requestedColorFormat,
                                               dynamicSurfaceVoxelVertexSpecification, fragmentShaderSpecification,
                                               false, SDL_GPU_COMPAREOP_GREATER_OR_EQUAL, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireDynamicSurfaceVoxelDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, SurfaceDepthPassMode depthPassMode) {
    return acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-dynamic-voxels",
                                           dynamicSurfaceVoxelVertexSpecification, depthPassMode,
                                           SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::world
