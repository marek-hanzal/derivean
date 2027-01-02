#pragma once

#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapResources.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::virtualShadowMaps::detail {

inline void releaseBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

[[nodiscard]] inline SDL_GPUBuffer* createVirtualShadowStorageBuffer(SDL_GPUDevice* device,
                                                                     SDL_GPUBufferUsageFlags usage,
                                                                     std::uint32_t byteSize) noexcept {
    const SDL_GPUBufferCreateInfo bufferDescription{
        .usage = usage,
        .size = byteSize,
        .props = 0U,
    };
    return SDL_CreateGPUBuffer(device, &bufferDescription);
}

inline void releaseVirtualShadowMapResources(SDL_GPUDevice* device, VirtualShadowMapResources& resources) noexcept {
    if (device != nullptr) {
        for (VirtualShadowTelemetryReadbackSlot& slot : resources.telemetryRingSlots) {
            if (slot.pendingFence != nullptr) {
                SDL_ReleaseGPUFence(device, slot.pendingFence);
                slot.pendingFence = nullptr;
            }
            if (slot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, slot.downloadTransferBuffer);
                slot.downloadTransferBuffer = nullptr;
            }
            slot.inFlight = false;
        }
        if (resources.physicalPagePoolTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, resources.physicalPagePoolTexture);
        }
    }
    resources.physicalPagePoolTexture = nullptr;
    releaseBufferIfValid(device, resources.virtualPageTableBuffer);
    releaseBufferIfValid(device, resources.virtualPageGlobalCoordinatesBuffer);
    releaseBufferIfValid(device, resources.physicalPageMetadataBuffer);
    releaseBufferIfValid(device, resources.dirtyPageWorkListBuffer);
    releaseBufferIfValid(device, resources.patchPageDrawPairsBuffer);
    releaseBufferIfValid(device, resources.indirectDrawAndCountersBuffer);
    resources = {};
}

[[nodiscard]] inline bool ensureVirtualShadowMapResourcesAllocated(SDL_GPUDevice* device,
                                                                   VirtualShadowMapResources& resources) noexcept {
    if (device == nullptr) {
        return false;
    }
    if (resources.isComplete()) {
        return true;
    }
    releaseVirtualShadowMapResources(device, resources);

    const SDL_GPUTextureCreateInfo atlasDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = virtualShadowPhysicalAtlasResolutionTexels,
        .height = virtualShadowPhysicalAtlasResolutionTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    resources.physicalPagePoolTexture = SDL_CreateGPUTexture(device, &atlasDescription);

    constexpr SDL_GPUBufferUsageFlags pageTableUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                       SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                       SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    constexpr SDL_GPUBufferUsageFlags computeReadWriteUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUBufferUsageFlags dirtyJobUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                      SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                      SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    constexpr SDL_GPUBufferUsageFlags indirectCounterUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                             SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                             SDL_GPU_BUFFERUSAGE_INDIRECT;

    const std::uint32_t pageTableBytes = virtualShadowTotalVirtualPageCount * sizeof(std::uint32_t);
    const std::uint32_t pageCoordinateBytes = virtualShadowTotalVirtualPageCount * sizeof(glm::ivec2);
    const std::uint32_t physicalMetadataBytes = virtualShadowPhysicalPoolPageCount * sizeof(glm::uvec4);
    const std::uint32_t dirtyJobBytes =
        virtualShadowMaximumDirtyPagesPerFrame * static_cast<std::uint32_t>(sizeof(VirtualShadowDirtyPageJob));
    const std::uint32_t drawPairBytes =
        virtualShadowMaximumPatchPageDrawPairs * static_cast<std::uint32_t>(sizeof(VirtualShadowPatchPageDrawPair));
    const std::uint32_t counterBytes = virtualShadowCounterWordCount * sizeof(std::uint32_t);

    resources.virtualPageTableBuffer = createVirtualShadowStorageBuffer(device, pageTableUsage, pageTableBytes);
    resources.virtualPageGlobalCoordinatesBuffer =
        createVirtualShadowStorageBuffer(device, computeReadWriteUsage, pageCoordinateBytes);
    resources.physicalPageMetadataBuffer =
        createVirtualShadowStorageBuffer(device, computeReadWriteUsage, physicalMetadataBytes);
    resources.dirtyPageWorkListBuffer = createVirtualShadowStorageBuffer(device, dirtyJobUsage, dirtyJobBytes);
    resources.patchPageDrawPairsBuffer = createVirtualShadowStorageBuffer(device, dirtyJobUsage, drawPairBytes);
    resources.indirectDrawAndCountersBuffer =
        createVirtualShadowStorageBuffer(device, indirectCounterUsage, counterBytes);

    const SDL_GPUTransferBufferCreateInfo downloadInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = counterBytes,
        .props = 0U,
    };
    bool ringSlotsReady = true;
    for (VirtualShadowTelemetryReadbackSlot& slot : resources.telemetryRingSlots) {
        slot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &downloadInfo);
        slot.pendingFence = nullptr;
        slot.inFlight = false;
        ringSlotsReady &= (slot.downloadTransferBuffer != nullptr);
    }

    if (!resources.isComplete() || !ringSlotsReady) {
        releaseVirtualShadowMapResources(device, resources);
        return false;
    }

    const std::size_t atlasBytes = static_cast<std::size_t>(virtualShadowPhysicalAtlasResolutionTexels) *
                                   static_cast<std::size_t>(virtualShadowPhysicalAtlasResolutionTexels) * 4ULL;
    resources.allocatedGpuBytes = atlasBytes + pageTableBytes + pageCoordinateBytes + physicalMetadataBytes +
                                  dirtyJobBytes + drawPairBytes + counterBytes;
    return true;
}

} // namespace derivean::render::virtualShadowMaps::detail
