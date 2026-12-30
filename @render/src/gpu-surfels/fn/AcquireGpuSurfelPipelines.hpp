#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::gpuSurfels {

struct GpuSurfelPipelineSet {
    SDL_GPUComputePipeline* scatterSurfelsPipeline = nullptr;
    SDL_GPUComputePipeline* resetStatePipeline = nullptr;
    SDL_GPUComputePipeline* cullBricksPipeline = nullptr;
    SDL_GPUComputePipeline* cullAndBinSurfelsPipeline = nullptr;
    SDL_GPUComputePipeline* rasterizeSmallDepthPipeline = nullptr;
    SDL_GPUComputePipeline* rasterizeSmallWinnerPipeline = nullptr;
    SDL_GPUComputePipeline* rasterizeLargeTilesPipeline = nullptr;
    SDL_GPUComputePipeline* resolveVisibilityPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return scatterSurfelsPipeline != nullptr && resetStatePipeline != nullptr && cullBricksPipeline != nullptr &&
               cullAndBinSurfelsPipeline != nullptr && rasterizeSmallDepthPipeline != nullptr &&
               rasterizeSmallWinnerPipeline != nullptr && rasterizeLargeTilesPipeline != nullptr &&
               resolveVisibilityPipeline != nullptr;
    }
};

[[nodiscard]] inline GpuSurfelPipelineSet acquireGpuSurfelPipelineSet(const device::GraphicsDevice& graphicsDevice) {
    GpuSurfelPipelineSet pipelines{};
    pipelines.scatterSurfelsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/ScatterSparseSdfSurfels.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 3U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = gpuSurfelSlotsPerBrick,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.resetStatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/ResetSurfelFrameState.comp",
        .readWriteStorageBufferCount = 3U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.cullBricksPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/CullSurfelBricks.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.cullAndBinSurfelsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/CullAndBinSurfels.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 5U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 4U,
        .threadCountX = gpuSurfelSlotsPerBrick,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.rasterizeSmallDepthPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/RasterizeSmallSurfelsDepth.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.rasterizeSmallWinnerPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/RasterizeSmallSurfelsWinner.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.rasterizeLargeTilesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/RasterizeLargeSurfelTiles.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 3U,
        .threadCountX = gpuSurfelTileSizePixels,
        .threadCountY = gpuSurfelTileSizePixels,
        .threadCountZ = 1U,
    });
    pipelines.resolveVisibilityPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-surfels/ResolveSurfelVisibility.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = visibilityBuffer::visibilityComputeThreadGroupSize,
        .threadCountY = visibilityBuffer::visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    return pipelines;
}

} // namespace derivean::render::gpuSurfels
