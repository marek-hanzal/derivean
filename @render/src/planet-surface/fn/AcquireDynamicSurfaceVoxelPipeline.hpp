#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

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

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireDynamicSurfaceVoxelDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, SurfaceDepthPassMode depthPassMode) {
    return acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-dynamic-voxels",
                                           dynamicSurfaceVoxelVertexSpecification, depthPassMode,
                                           SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::world
