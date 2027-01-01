#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "gpu-surfels/schema/GpuSurfelBrickSummary.hpp"
#include "gpu-surfels/schema/GpuSurfelRecord.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::gpuSurfels {

struct GpuSurfelBufferResources {
    SDL_GPUBuffer* surfelPoolBuffer = nullptr;
    SDL_GPUBuffer* brickSlotOriginBuffer = nullptr;
    SDL_GPUBuffer* brickMetadataBuffer = nullptr;
    SDL_GPUBuffer* brickScatterSummaryBuffer = nullptr;
    SDL_GPUBuffer* scatterJobsBuffer = nullptr;
    SDL_GPUBuffer* visibleBrickIndicesBuffer = nullptr;
    SDL_GPUBuffer* smallVisibleSurfelIndicesBuffer = nullptr;
    SDL_GPUBuffer* tileSurfelCountsBuffer = nullptr;
    SDL_GPUBuffer* tileSurfelListsBuffer = nullptr;
    SDL_GPUBuffer* nonEmptyTileIndicesBuffer = nullptr;
    SDL_GPUBuffer* indirectAndCountersBuffer = nullptr;
    SDL_GPUTransferBuffer* brickMetadataTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* scatterJobsTransferBuffer = nullptr;
    SDL_GPUTexture* fallbackHiZTexture = nullptr;

    std::uint32_t allocatedTileCapacity = 0U;
    std::size_t fixedPoolGpuBytes = 0U;
    std::size_t tileBuffersGpuBytes = 0U;
    bool fallbackHiZInitialized = false;
    bool pendingFallbackHiZInitialization = false;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return fixedPoolGpuBytes + tileBuffersGpuBytes;
    }
};

inline void releaseGpuSurfelBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

inline void releaseGpuSurfelTransferIfValid(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transferBuffer) noexcept {
    if (device != nullptr && transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    }
    transferBuffer = nullptr;
}

inline void releaseGpuSurfelTileBuffers(SDL_GPUDevice* device, GpuSurfelBufferResources& resources) noexcept {
    releaseGpuSurfelBufferIfValid(device, resources.tileSurfelCountsBuffer);
    releaseGpuSurfelBufferIfValid(device, resources.tileSurfelListsBuffer);
    releaseGpuSurfelBufferIfValid(device, resources.nonEmptyTileIndicesBuffer);
    resources.allocatedTileCapacity = 0U;
    resources.tileBuffersGpuBytes = 0U;
}

inline void releaseGpuSurfelBufferResources(SDL_GPUDevice* device, GpuSurfelBufferResources& resources) noexcept {
    if (device != nullptr) {
        releaseGpuSurfelTileBuffers(device, resources);
        releaseGpuSurfelBufferIfValid(device, resources.surfelPoolBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.brickSlotOriginBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.brickMetadataBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.brickScatterSummaryBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.scatterJobsBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.visibleBrickIndicesBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.smallVisibleSurfelIndicesBuffer);
        releaseGpuSurfelBufferIfValid(device, resources.indirectAndCountersBuffer);
        releaseGpuSurfelTransferIfValid(device, resources.brickMetadataTransferBuffer);
        releaseGpuSurfelTransferIfValid(device, resources.scatterJobsTransferBuffer);
        device::releaseTextureIfValid(device, resources.fallbackHiZTexture);
    }
    resources = {};
}

[[nodiscard]] inline bool createGpuSurfelBufferResources(SDL_GPUDevice* device,
                                                         GpuSurfelBufferResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo createInformation{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &createInformation);
    };
    const auto createUploadTransfer = [&](std::uint32_t byteSize) noexcept {
        const SDL_GPUTransferBufferCreateInfo createInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteSize, 0U};
        return SDL_CreateGPUTransferBuffer(device, &createInformation);
    };

    constexpr std::uint32_t surfelPoolBytes =
        gpuSurfelPoolCapacity * static_cast<std::uint32_t>(sizeof(GpuSurfelRecord));
    constexpr std::uint32_t brickSlotOriginBytes = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity *
                                                   static_cast<std::uint32_t>(gpuSurfelBrickSlotOriginByteSize);
    constexpr std::uint32_t brickMetadataBytes = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity *
                                                 static_cast<std::uint32_t>(sizeof(GpuSurfelBrickMetadata));
    constexpr std::uint32_t brickSummaryBytes =
        terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity * static_cast<std::uint32_t>(sizeof(GpuSurfelBrickSummary));
    constexpr std::uint32_t scatterJobsBytes =
        terrain::sparseSdf::sparseSdfMaximumBakeJobsPerDispatch *
        static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::SparseSdfBrickBakeJob));
    constexpr std::uint32_t visibleBricksBytes =
        terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t smallVisibleIndicesBytes =
        gpuSurfelMaximumSmallVisibleCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t indirectAndCountersBytes =
        gpuSurfelIndirectAndCounterWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));

    resourcesOut.surfelPoolBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, surfelPoolBytes);
    resourcesOut.brickSlotOriginBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, brickSlotOriginBytes);
    resourcesOut.brickMetadataBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, brickMetadataBytes);
    resourcesOut.brickScatterSummaryBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, brickSummaryBytes);
    resourcesOut.scatterJobsBuffer = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, scatterJobsBytes);
    resourcesOut.visibleBrickIndicesBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, visibleBricksBytes);
    resourcesOut.smallVisibleSurfelIndicesBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, smallVisibleIndicesBytes);
    resourcesOut.indirectAndCountersBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_INDIRECT,
                     indirectAndCountersBytes);

    resourcesOut.brickMetadataTransferBuffer = createUploadTransfer(brickMetadataBytes);
    resourcesOut.scatterJobsTransferBuffer = createUploadTransfer(scatterJobsBytes);
    resourcesOut.fallbackHiZTexture =
        device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER, 1U);

    const bool allAllocated =
        resourcesOut.surfelPoolBuffer != nullptr && resourcesOut.brickSlotOriginBuffer != nullptr &&
        resourcesOut.brickMetadataBuffer != nullptr && resourcesOut.brickScatterSummaryBuffer != nullptr &&
        resourcesOut.scatterJobsBuffer != nullptr && resourcesOut.visibleBrickIndicesBuffer != nullptr &&
        resourcesOut.smallVisibleSurfelIndicesBuffer != nullptr && resourcesOut.indirectAndCountersBuffer != nullptr &&
        resourcesOut.brickMetadataTransferBuffer != nullptr && resourcesOut.scatterJobsTransferBuffer != nullptr &&
        resourcesOut.fallbackHiZTexture != nullptr;
    if (!allAllocated) {
        releaseGpuSurfelBufferResources(device, resourcesOut);
        return false;
    }

    constexpr std::size_t computedFixedPoolGpuBytes = static_cast<std::size_t>(surfelPoolBytes) + brickSlotOriginBytes +
                                                      brickMetadataBytes + brickSummaryBytes + scatterJobsBytes +
                                                      visibleBricksBytes + smallVisibleIndicesBytes +
                                                      indirectAndCountersBytes + gpuSurfelFallbackHiZTextureBytes;
    static_assert(computedFixedPoolGpuBytes == gpuSurfelFixedPoolGpuBytes);
    resourcesOut.fixedPoolGpuBytes = computedFixedPoolGpuBytes;
    return true;
}

[[nodiscard]] inline bool ensureGpuSurfelScreenTileBuffersAllocated(SDL_GPUDevice* device,
                                                                    std::uint32_t requiredTileCount,
                                                                    GpuSurfelBufferResources& resources) noexcept {
    if (device == nullptr || requiredTileCount == 0U || requiredTileCount > gpuSurfelMaximumSupportedTileCount) {
        return false;
    }
    if (resources.allocatedTileCapacity >= requiredTileCount && resources.tileSurfelCountsBuffer != nullptr &&
        resources.tileSurfelListsBuffer != nullptr && resources.nonEmptyTileIndicesBuffer != nullptr) {
        return true;
    }
    releaseGpuSurfelTileBuffers(device, resources);

    const std::uint32_t countsBytes = requiredTileCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const std::uint32_t listsBytes =
        requiredTileCount * gpuSurfelMaximumEntriesPerTile * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const std::uint32_t nonEmptyIndicesBytes = countsBytes;
    if (resources.fixedPoolGpuBytes + countsBytes + listsBytes + nonEmptyIndicesBytes >
        gpuSurfelMaximumAllowedGpuBytes) {
        return false;
    }
    const SDL_GPUBufferCreateInfo countsInformation{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, countsBytes, 0U};
    const SDL_GPUBufferCreateInfo listsInformation{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, listsBytes, 0U};
    const SDL_GPUBufferCreateInfo nonEmptyInformation{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, nonEmptyIndicesBytes, 0U};
    resources.tileSurfelCountsBuffer = SDL_CreateGPUBuffer(device, &countsInformation);
    resources.tileSurfelListsBuffer = SDL_CreateGPUBuffer(device, &listsInformation);
    resources.nonEmptyTileIndicesBuffer = SDL_CreateGPUBuffer(device, &nonEmptyInformation);
    if (resources.tileSurfelCountsBuffer == nullptr || resources.tileSurfelListsBuffer == nullptr ||
        resources.nonEmptyTileIndicesBuffer == nullptr) {
        releaseGpuSurfelTileBuffers(device, resources);
        return false;
    }
    resources.allocatedTileCapacity = requiredTileCount;
    resources.tileBuffersGpuBytes =
        static_cast<std::size_t>(countsBytes) + listsBytes + static_cast<std::size_t>(nonEmptyIndicesBytes);
    return true;
}

} // namespace derivean::render::gpuSurfels
