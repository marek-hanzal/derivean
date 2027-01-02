#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::gpuMeshlets {

// Shared compute pipeline acquisition for the Nanite-style 64-bit atomicMax Software Visibility Buffer clear and
// micro-triangle rasterization passes (reused identically by AdaptiveTerrainRenderer and GpuTerrainMeshletRenderer).
inline void acquireGpuMeshletSoftwareRasterPipelines(const device::GraphicsDevice& graphicsDevice,
                                                     SDL_GPUComputePipeline*& clearSoftwareVisibilityPipelineOut,
                                                     SDL_GPUComputePipeline*& softwareRasterizePipelineOut) {
    clearSoftwareVisibilityPipelineOut = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/ClearSoftwareVisibilityBuffer.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 256U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    softwareRasterizePipelineOut = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/SoftwareRasterizeGpuMeshlets.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 192U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
}

} // namespace derivean::render::gpuMeshlets
