#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfIndirectionUpdate.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>

namespace derivean::render::sparseSdf::detail {

struct SparseSdfGpuResourceBundle {
    SDL_GPUTexture* brickAtlasTexture = nullptr;
    SDL_GPUTexture* indirectionClipmapTexture = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* stackRecipesBuffer = nullptr;
    SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
    SDL_GPUBuffer* gridStateStorageBuffer = nullptr;
    SDL_GPUBuffer* indirectionUpdatesBuffer = nullptr;
    SDL_GPUBuffer* bakeJobsBuffer = nullptr;

    SDL_GPUTransferBuffer* clipmapTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* tablesTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* gridUniformTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* indirectionTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* bakeJobsTransferBuffer = nullptr;

    SDL_GPUComputePipeline* updateIndirectionPipeline = nullptr;
    SDL_GPUComputePipeline* bakeBricksPipeline = nullptr;
    SDL_GPUComputePipeline* evaluateCollisionBubblePipeline = nullptr;
    SDL_GPUComputePipeline* raymarchVisibilityPipeline = nullptr;
    SDL_GPUComputePipeline* resolveVisibilityPipeline = nullptr;
    std::size_t allocatedGpuBytes = 0U;
};

inline void releaseGpuBufferSlot(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

inline void releaseGpuTransferSlot(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transfer) noexcept {
    if (device != nullptr && transfer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    }
    transfer = nullptr;
}

inline void releaseGpuTextureSlot(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

inline void releaseSparseSdfGpuResources(SDL_GPUDevice* device, SparseSdfGpuResourceBundle& bundle) noexcept {
    releaseGpuTextureSlot(device, bundle.brickAtlasTexture);
    releaseGpuTextureSlot(device, bundle.indirectionClipmapTexture);
    releaseGpuBufferSlot(device, bundle.columnContextClipmapBuffer);
    releaseGpuBufferSlot(device, bundle.stackRecipesBuffer);
    releaseGpuBufferSlot(device, bundle.stratigraphyRecordsBuffer);
    releaseGpuBufferSlot(device, bundle.gridStateStorageBuffer);
    releaseGpuBufferSlot(device, bundle.indirectionUpdatesBuffer);
    releaseGpuBufferSlot(device, bundle.bakeJobsBuffer);
    releaseGpuTransferSlot(device, bundle.clipmapTransferBuffer);
    releaseGpuTransferSlot(device, bundle.tablesTransferBuffer);
    releaseGpuTransferSlot(device, bundle.gridUniformTransferBuffer);
    releaseGpuTransferSlot(device, bundle.indirectionTransferBuffer);
    releaseGpuTransferSlot(device, bundle.bakeJobsTransferBuffer);
    bundle.updateIndirectionPipeline = nullptr;
    bundle.bakeBricksPipeline = nullptr;
    bundle.evaluateCollisionBubblePipeline = nullptr;
    bundle.raymarchVisibilityPipeline = nullptr;
    bundle.resolveVisibilityPipeline = nullptr;
    bundle.allocatedGpuBytes = 0U;
}

[[nodiscard]] inline bool initializeSparseSdfGpuResources(const device::GraphicsDevice& graphicsDevice,
                                                          SparseSdfGpuResourceBundle& bundle) {
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    constexpr SDL_GPUTextureUsageFlags atlasUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags indirectionUsage = SDL_GPU_TEXTUREUSAGE_GRAPHICS_STORAGE_READ |
                                                          SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ |
                                                          SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    if (!SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R16_FLOAT, SDL_GPU_TEXTURETYPE_3D, atlasUsage) ||
        !SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R32_UINT, SDL_GPU_TEXTURETYPE_3D,
                                      indirectionUsage)) {
        std::fprintf(stderr, "[sparse-sdf] GPU device lacks 3D R16_FLOAT or R32_UINT storage texture support.\n");
        return false;
    }

    const SDL_GPUTextureCreateInfo atlasTextureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R16_FLOAT,
        .usage = atlasUsage,
        .width = sparseSdfAtlasWidthTexels,
        .height = sparseSdfAtlasHeightTexels,
        .layer_count_or_depth = sparseSdfAtlasDepthTexels,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    const SDL_GPUTextureCreateInfo indirectionTextureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R32_UINT,
        .usage = indirectionUsage,
        .width = sparseSdfIndirectionTextureWidth,
        .height = sparseSdfIndirectionTextureHeight,
        .layer_count_or_depth = sparseSdfIndirectionTextureDepth,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    bundle.brickAtlasTexture = SDL_CreateGPUTexture(device, &atlasTextureDescription);
    bundle.indirectionClipmapTexture = SDL_CreateGPUTexture(device, &indirectionTextureDescription);

    constexpr std::uint32_t clipmapBytes =
        sparseSdfClipmapTotalCellCount * static_cast<std::uint32_t>(sizeof(GpuColumnContextCell));
    constexpr std::uint32_t recipesBytes =
        sparseSdfMaximumStackRecipes * static_cast<std::uint32_t>(sizeof(GpuGeologicalStackRecipe));
    constexpr std::uint32_t stratigraphyBytes =
        sparseSdfMaximumStratigraphyRecords * static_cast<std::uint32_t>(sizeof(GpuColumnStratigraphyRecord));
    constexpr std::uint32_t gridStateBytes = static_cast<std::uint32_t>(sizeof(SparseSdfGridUniforms));
    constexpr std::uint32_t indirectionUpdatesBytes =
        sparseSdfMaximumIndirectionUpdatesPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfIndirectionUpdate));
    constexpr std::uint32_t bakeJobsBytes =
        sparseSdfMaximumBakeJobsPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfBrickBakeJob));
    constexpr std::uint32_t tablesTransferBytes = std::max({recipesBytes, stratigraphyBytes, gridStateBytes});

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t bytes) noexcept {
        const SDL_GPUBufferCreateInfo bufferDescription{usage, bytes, 0U};
        return SDL_CreateGPUBuffer(device, &bufferDescription);
    };
    const auto makeUpload = [&](std::uint32_t bytes) noexcept {
        const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
        return SDL_CreateGPUTransferBuffer(device, &transferDescription);
    };
    bundle.columnContextClipmapBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, clipmapBytes);
    bundle.stackRecipesBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, recipesBytes);
    bundle.stratigraphyRecordsBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, stratigraphyBytes);
    bundle.gridStateStorageBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, gridStateBytes);
    bundle.indirectionUpdatesBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indirectionUpdatesBytes);
    bundle.bakeJobsBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, bakeJobsBytes);

    bundle.clipmapTransferBuffer = makeUpload(sparseSdfClipmapTransferBufferBytes);
    bundle.tablesTransferBuffer = makeUpload(tablesTransferBytes);
    bundle.gridUniformTransferBuffer = makeUpload(sparseSdfGridUniformTransferBufferBytes);
    bundle.indirectionTransferBuffer = makeUpload(indirectionUpdatesBytes);
    bundle.bakeJobsTransferBuffer = makeUpload(bakeJobsBytes);

    bundle.updateIndirectionPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/UpdateSparseSdfIndirection.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    bundle.bakeBricksPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/BakeSparseSdfBricks.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 9U,
        .threadCountY = 9U,
        .threadCountZ = 1U,
    });
    bundle.evaluateCollisionBubblePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/EvaluateCollisionBubbleSdf.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    bundle.raymarchVisibilityPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/RaymarchSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    bundle.resolveVisibilityPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/ResolveSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });

    const bool allAllocated =
        bundle.brickAtlasTexture != nullptr && bundle.indirectionClipmapTexture != nullptr &&
        bundle.columnContextClipmapBuffer != nullptr && bundle.stackRecipesBuffer != nullptr &&
        bundle.stratigraphyRecordsBuffer != nullptr && bundle.gridStateStorageBuffer != nullptr &&
        bundle.indirectionUpdatesBuffer != nullptr && bundle.bakeJobsBuffer != nullptr &&
        bundle.clipmapTransferBuffer != nullptr && bundle.tablesTransferBuffer != nullptr &&
        bundle.gridUniformTransferBuffer != nullptr && bundle.indirectionTransferBuffer != nullptr &&
        bundle.bakeJobsTransferBuffer != nullptr && bundle.updateIndirectionPipeline != nullptr &&
        bundle.bakeBricksPipeline != nullptr && bundle.evaluateCollisionBubblePipeline != nullptr &&
        bundle.raymarchVisibilityPipeline != nullptr && bundle.resolveVisibilityPipeline != nullptr;
    if (!allAllocated) {
        releaseSparseSdfGpuResources(device, bundle);
        return false;
    }

    constexpr std::size_t atlasBytes = static_cast<std::size_t>(sparseSdfAtlasWidthTexels) *
                                       sparseSdfAtlasHeightTexels * sparseSdfAtlasDepthTexels * 2ULL;
    constexpr std::size_t indirectionBytes = static_cast<std::size_t>(sparseSdfIndirectionTextureWidth) *
                                             sparseSdfIndirectionTextureHeight * sparseSdfIndirectionTextureDepth *
                                             4ULL;
    bundle.allocatedGpuBytes = atlasBytes + indirectionBytes + clipmapBytes + recipesBytes + stratigraphyBytes +
                               gridStateBytes + indirectionUpdatesBytes + bakeJobsBytes;
    return true;
}

} // namespace derivean::render::sparseSdf::detail
