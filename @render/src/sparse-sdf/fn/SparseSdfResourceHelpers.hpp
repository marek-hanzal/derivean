// Cohesive Band A GPU Sparse SDF resource allocation and pipeline acquisition helpers (406 lines): owns 3D brick
// atlas, 4-ring indirection clipmap, cone pretrace texture, compacted sharp-tile buffers, and compute pipelines.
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
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

namespace derivean::render::sparseSdf::detail {

using namespace terrain::sparseSdf;

struct SparseSdfGpuResourceBundle {
    SDL_GPUTexture* brickAtlasTexture = nullptr;
    SDL_GPUTexture* indirectionClipmapTexture = nullptr;
    SDL_GPUTexture* conePretraceStartTexture = nullptr;
    std::uint32_t conePretraceWidth = 0U;
    std::uint32_t conePretraceHeight = 0U;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* stackRecipesBuffer = nullptr;
    SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
    SDL_GPUBuffer* gridStateStorageBuffer = nullptr;
    SDL_GPUBuffer* indirectionUpdatesBuffer = nullptr;
    SDL_GPUBuffer* bakeJobsBuffer = nullptr;
    SDL_GPUBuffer* sharpTileIndirectDispatchBuffer = nullptr;
    SDL_GPUBuffer* sharpTileRecordsBuffer = nullptr;
    std::uint32_t sharpTileCapacityPerKind = 0U;

    SDL_GPUTransferBuffer* clipmapTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* tablesTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* gridUniformTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* indirectionTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* bakeJobsTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* sharpTileIndirectResetTransferBuffer = nullptr;

    SDL_GPUComputePipeline* updateIndirectionPipeline = nullptr;
    SDL_GPUComputePipeline* bakeBricksPipeline = nullptr;
    SDL_GPUComputePipeline* evaluateCollisionBubblePipeline = nullptr;
    SDL_GPUComputePipeline* pretraceConePipeline = nullptr;
    SDL_GPUComputePipeline* raymarchVisibilityPipeline = nullptr;
    SDL_GPUComputePipeline* refineColumnarSharpPipeline = nullptr;
    SDL_GPUComputePipeline* refineFacetedSharpPipeline = nullptr;
    SDL_GPUComputePipeline* resolveVisibilityPipeline = nullptr;
    SDL_GPUComputePipeline* traceConeLightingPipeline = nullptr;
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
    releaseGpuTextureSlot(device, bundle.conePretraceStartTexture);
    bundle.conePretraceWidth = 0U;
    bundle.conePretraceHeight = 0U;
    releaseGpuBufferSlot(device, bundle.columnContextClipmapBuffer);
    releaseGpuBufferSlot(device, bundle.stackRecipesBuffer);
    releaseGpuBufferSlot(device, bundle.stratigraphyRecordsBuffer);
    releaseGpuBufferSlot(device, bundle.gridStateStorageBuffer);
    releaseGpuBufferSlot(device, bundle.indirectionUpdatesBuffer);
    releaseGpuBufferSlot(device, bundle.bakeJobsBuffer);
    releaseGpuBufferSlot(device, bundle.sharpTileIndirectDispatchBuffer);
    releaseGpuBufferSlot(device, bundle.sharpTileRecordsBuffer);
    bundle.sharpTileCapacityPerKind = 0U;
    releaseGpuTransferSlot(device, bundle.clipmapTransferBuffer);
    releaseGpuTransferSlot(device, bundle.tablesTransferBuffer);
    releaseGpuTransferSlot(device, bundle.gridUniformTransferBuffer);
    releaseGpuTransferSlot(device, bundle.indirectionTransferBuffer);
    releaseGpuTransferSlot(device, bundle.bakeJobsTransferBuffer);
    releaseGpuTransferSlot(device, bundle.sharpTileIndirectResetTransferBuffer);
    bundle.updateIndirectionPipeline = nullptr;
    bundle.bakeBricksPipeline = nullptr;
    bundle.evaluateCollisionBubblePipeline = nullptr;
    bundle.pretraceConePipeline = nullptr;
    bundle.raymarchVisibilityPipeline = nullptr;
    bundle.refineColumnarSharpPipeline = nullptr;
    bundle.refineFacetedSharpPipeline = nullptr;
    bundle.resolveVisibilityPipeline = nullptr;
    bundle.traceConeLightingPipeline = nullptr;
    bundle.allocatedGpuBytes = 0U;
}

[[nodiscard]] inline bool ensureSparseSdfConePretraceTexture(SDL_GPUDevice* device, SparseSdfGpuResourceBundle& bundle,
                                                             std::uint32_t viewportWidth,
                                                             std::uint32_t viewportHeight) noexcept {
    if (device == nullptr || viewportWidth == 0U || viewportHeight == 0U) {
        return false;
    }
    const std::uint32_t targetWidth = (viewportWidth + 3U) >> 2U;
    const std::uint32_t targetHeight = (viewportHeight + 3U) >> 2U;
    if (bundle.conePretraceStartTexture != nullptr && bundle.conePretraceWidth == targetWidth &&
        bundle.conePretraceHeight == targetHeight) {
        return true;
    }
    const std::size_t previousBytes =
        static_cast<std::size_t>(bundle.conePretraceWidth) * bundle.conePretraceHeight * 4ULL;
    releaseGpuTextureSlot(device, bundle.conePretraceStartTexture);
    bundle.allocatedGpuBytes -= std::min(bundle.allocatedGpuBytes, previousBytes);
    bundle.conePretraceWidth = 0U;
    bundle.conePretraceHeight = 0U;

    const SDL_GPUTextureCreateInfo pretraceDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = targetWidth,
        .height = targetHeight,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    bundle.conePretraceStartTexture = SDL_CreateGPUTexture(device, &pretraceDescription);
    if (bundle.conePretraceStartTexture == nullptr) {
        return false;
    }
    bundle.conePretraceWidth = targetWidth;
    bundle.conePretraceHeight = targetHeight;
    bundle.allocatedGpuBytes += static_cast<std::size_t>(targetWidth) * targetHeight * 4ULL;
    return true;
}

[[nodiscard]] inline bool ensureSparseSdfSharpTileRecordsBuffer(SDL_GPUDevice* device,
                                                                SparseSdfGpuResourceBundle& bundle,
                                                                std::uint32_t viewportWidth,
                                                                std::uint32_t viewportHeight) noexcept {
    if (device == nullptr || viewportWidth == 0U || viewportHeight == 0U) {
        return false;
    }
    const std::uint32_t tilesX = (viewportWidth + 7U) / 8U;
    const std::uint32_t tilesY = (viewportHeight + 7U) / 8U;
    const std::uint32_t targetTilesPerKind = std::max(tilesX * tilesY, sparseSdfMinimumSharpTileCountPerKind);
    if (bundle.sharpTileRecordsBuffer != nullptr && bundle.sharpTileCapacityPerKind == targetTilesPerKind) {
        return true;
    }
    const std::size_t previousBytes =
        static_cast<std::size_t>(bundle.sharpTileCapacityPerKind) * 2ULL * sparseSdfSharpTileRecordByteStride;
    releaseGpuBufferSlot(device, bundle.sharpTileRecordsBuffer);
    bundle.allocatedGpuBytes -= std::min(bundle.allocatedGpuBytes, previousBytes);
    bundle.sharpTileCapacityPerKind = 0U;

    const std::size_t targetBytesSize =
        static_cast<std::size_t>(targetTilesPerKind) * 2ULL * sparseSdfSharpTileRecordByteStride;
    if (targetBytesSize > std::numeric_limits<std::uint32_t>::max()) {
        return false;
    }
    const SDL_GPUBufferCreateInfo bufferDescription{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        static_cast<std::uint32_t>(targetBytesSize),
        0U,
    };
    bundle.sharpTileRecordsBuffer = SDL_CreateGPUBuffer(device, &bufferDescription);
    if (bundle.sharpTileRecordsBuffer == nullptr) {
        return false;
    }
    bundle.sharpTileCapacityPerKind = targetTilesPerKind;
    bundle.allocatedGpuBytes += targetBytesSize;
    return true;
}

[[nodiscard]] inline bool ensureSparseSdfBandABrickResources(SDL_GPUDevice* device,
                                                             SparseSdfGpuResourceBundle& bundle) noexcept {
    if (bundle.brickAtlasTexture != nullptr && bundle.indirectionClipmapTexture != nullptr &&
        bundle.indirectionUpdatesBuffer != nullptr && bundle.bakeJobsBuffer != nullptr &&
        bundle.sharpTileIndirectDispatchBuffer != nullptr && bundle.sharpTileRecordsBuffer != nullptr &&
        bundle.indirectionTransferBuffer != nullptr && bundle.bakeJobsTransferBuffer != nullptr &&
        bundle.sharpTileIndirectResetTransferBuffer != nullptr) {
        return true;
    }
    if (device == nullptr) {
        return false;
    }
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

    constexpr std::uint32_t indirectionUpdatesBytes =
        sparseSdfMaximumIndirectionUpdatesPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfIndirectionUpdate));
    constexpr std::uint32_t bakeJobsBytes =
        sparseSdfMaximumBakeJobsPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfBrickBakeJob));
    constexpr std::uint32_t sharpTileRecordsBytes =
        sparseSdfMinimumSharpTileCountPerKind * 2U * sparseSdfSharpTileRecordByteStride;

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t bytes) noexcept {
        const SDL_GPUBufferCreateInfo bufferDescription{usage, bytes, 0U};
        return SDL_CreateGPUBuffer(device, &bufferDescription);
    };
    const auto makeUpload = [&](std::uint32_t bytes) noexcept {
        const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
        return SDL_CreateGPUTransferBuffer(device, &transferDescription);
    };
    bundle.indirectionUpdatesBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indirectionUpdatesBytes);
    bundle.bakeJobsBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, bakeJobsBytes);
    bundle.sharpTileIndirectDispatchBuffer =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT,
                   sparseSdfSharpTileIndirectDispatchBytes);
    bundle.sharpTileRecordsBuffer = makeBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sharpTileRecordsBytes);
    bundle.sharpTileCapacityPerKind =
        bundle.sharpTileRecordsBuffer != nullptr ? sparseSdfMinimumSharpTileCountPerKind : 0U;
    bundle.indirectionTransferBuffer = makeUpload(indirectionUpdatesBytes);
    bundle.bakeJobsTransferBuffer = makeUpload(bakeJobsBytes);
    bundle.sharpTileIndirectResetTransferBuffer = makeUpload(sparseSdfSharpTileIndirectDispatchBytes);
    if (bundle.sharpTileIndirectResetTransferBuffer != nullptr) {
        if (void* mapped = SDL_MapGPUTransferBuffer(device, bundle.sharpTileIndirectResetTransferBuffer, false);
            mapped != nullptr) {
            constexpr std::array<std::uint32_t, 8U> initialIndirectCommands{0U, 1U, 1U, 0U, 0U, 1U, 1U, 0U};
            std::memcpy(mapped, initialIndirectCommands.data(), sizeof(initialIndirectCommands));
            SDL_UnmapGPUTransferBuffer(device, bundle.sharpTileIndirectResetTransferBuffer);
        }
    }

    const bool bandAAllocated =
        bundle.brickAtlasTexture != nullptr && bundle.indirectionClipmapTexture != nullptr &&
        bundle.indirectionUpdatesBuffer != nullptr && bundle.bakeJobsBuffer != nullptr &&
        bundle.sharpTileIndirectDispatchBuffer != nullptr && bundle.sharpTileRecordsBuffer != nullptr &&
        bundle.indirectionTransferBuffer != nullptr && bundle.bakeJobsTransferBuffer != nullptr &&
        bundle.sharpTileIndirectResetTransferBuffer != nullptr;
    if (!bandAAllocated) {
        return false;
    }
    constexpr std::size_t atlasBytes = static_cast<std::size_t>(sparseSdfAtlasWidthTexels) *
                                       sparseSdfAtlasHeightTexels * sparseSdfAtlasDepthTexels * 2ULL;
    constexpr std::size_t indirectionBytes = static_cast<std::size_t>(sparseSdfIndirectionTextureWidth) *
                                             sparseSdfIndirectionTextureHeight * sparseSdfIndirectionTextureDepth *
                                             4ULL;
    bundle.allocatedGpuBytes += atlasBytes + indirectionBytes + indirectionUpdatesBytes + bakeJobsBytes +
                                sparseSdfSharpTileIndirectDispatchBytes + sharpTileRecordsBytes;
    return true;
}

[[nodiscard]] inline bool initializeSparseSdfGpuResources(const device::GraphicsDevice& graphicsDevice,
                                                          SparseSdfGpuResourceBundle& bundle) {
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    constexpr std::uint32_t clipmapBytes =
        sparseSdfClipmapTotalCellCount * static_cast<std::uint32_t>(sizeof(GpuColumnContextCell));
    constexpr std::uint32_t recipesBytes =
        sparseSdfMaximumStackRecipes * static_cast<std::uint32_t>(sizeof(GpuGeologicalStackRecipe));
    constexpr std::uint32_t stratigraphyBytes =
        sparseSdfMaximumStratigraphyRecords * static_cast<std::uint32_t>(sizeof(GpuColumnStratigraphyRecord));
    constexpr std::uint32_t gridStateBytes = static_cast<std::uint32_t>(sizeof(SparseSdfGridUniforms));
    constexpr std::uint32_t tablesTransferBytes = std::max({recipesBytes, stratigraphyBytes, gridStateBytes});

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t bytes) noexcept {
        const SDL_GPUBufferCreateInfo bufferDescription{usage, bytes, 0U};
        return SDL_CreateGPUBuffer(device, &bufferDescription);
    };
    const auto makeUpload = [&](std::uint32_t bytes) noexcept {
        const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
        return SDL_CreateGPUTransferBuffer(device, &transferDescription);
    };
    bundle.columnContextClipmapBuffer =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, clipmapBytes);
    bundle.stackRecipesBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, recipesBytes);
    bundle.stratigraphyRecordsBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, stratigraphyBytes);
    bundle.gridStateStorageBuffer = makeBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, gridStateBytes);

    bundle.clipmapTransferBuffer = makeUpload(sparseSdfClipmapTransferBufferBytes);
    bundle.tablesTransferBuffer = makeUpload(tablesTransferBytes);
    bundle.gridUniformTransferBuffer = makeUpload(sparseSdfGridUniformTransferBufferBytes);

    bundle.updateIndirectionPipeline = graphicsDevice.acquireCachedTerrainComputePipeline({
        .resourcePath = "shader/sparse-sdf/UpdateSparseSdfIndirection.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    bundle.bakeBricksPipeline = graphicsDevice.acquireCachedTerrainComputePipeline({
        .resourcePath = "shader/sparse-sdf/BakeSparseSdfBricks.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 9U,
        .threadCountY = 9U,
        .threadCountZ = 1U,
    });
    bundle.evaluateCollisionBubblePipeline = graphicsDevice.acquireCachedTerrainComputePipeline({
        .resourcePath = "shader/sparse-sdf/EvaluateCollisionBubbleSdf.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    bundle.pretraceConePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/PretraceSparseSdfCone.comp",
        .readOnlyStorageTextureCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    bundle.raymarchVisibilityPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/RaymarchSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 3U,
        .readOnlyStorageTextureCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    bundle.refineColumnarSharpPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/RefineColumnarSharpSparseSdf.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    bundle.refineFacetedSharpPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/RefineFacetedSharpSparseSdf.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    bundle.resolveVisibilityPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/ResolveSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 2U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    bundle.traceConeLightingPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/TraceSparseSdfConeLighting.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    const bool allAllocated =
        bundle.columnContextClipmapBuffer != nullptr && bundle.stackRecipesBuffer != nullptr &&
        bundle.stratigraphyRecordsBuffer != nullptr && bundle.gridStateStorageBuffer != nullptr &&
        bundle.clipmapTransferBuffer != nullptr && bundle.tablesTransferBuffer != nullptr &&
        bundle.gridUniformTransferBuffer != nullptr && bundle.updateIndirectionPipeline != nullptr &&
        bundle.bakeBricksPipeline != nullptr && bundle.evaluateCollisionBubblePipeline != nullptr &&
        bundle.pretraceConePipeline != nullptr && bundle.raymarchVisibilityPipeline != nullptr &&
        bundle.refineColumnarSharpPipeline != nullptr && bundle.refineFacetedSharpPipeline != nullptr &&
        bundle.resolveVisibilityPipeline != nullptr && bundle.traceConeLightingPipeline != nullptr;
    if (!allAllocated) {
        releaseSparseSdfGpuResources(device, bundle);
        return false;
    }

    bundle.allocatedGpuBytes =
        static_cast<std::size_t>(clipmapBytes) + recipesBytes + stratigraphyBytes + gridStateBytes;
    return true;
}

} // namespace derivean::render::sparseSdf::detail
