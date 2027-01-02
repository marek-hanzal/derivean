#pragma once

#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingResources.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::virtualTerrainTexturing::detail {

inline void releaseGpuBufferChecked(SDL_GPUDevice* device, SDL_GPUBuffer*& bufferHandle) noexcept {
    if (device != nullptr && bufferHandle != nullptr) {
        SDL_ReleaseGPUBuffer(device, bufferHandle);
    }
    bufferHandle = nullptr;
}

inline void releaseGpuTextureChecked(SDL_GPUDevice* device, SDL_GPUTexture*& textureHandle) noexcept {
    if (device != nullptr && textureHandle != nullptr) {
        SDL_ReleaseGPUTexture(device, textureHandle);
    }
    textureHandle = nullptr;
}

[[nodiscard]] inline SDL_GPUTexture* createPhysicalAtlasTexture(SDL_GPUDevice* device) noexcept {
    const SDL_GPUTextureCreateInfo createInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = virtualTerrainPhysicalAtlasWidthTexels,
        .height = virtualTerrainPhysicalAtlasHeightTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &createInfo);
}

[[nodiscard]] inline SDL_GPUBuffer* createStorageBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usageFlags,
                                                        std::uint32_t byteCount) noexcept {
    const SDL_GPUBufferCreateInfo createInfo{
        .usage = usageFlags,
        .size = byteCount,
        .props = 0U,
    };
    return SDL_CreateGPUBuffer(device, &createInfo);
}

inline void releaseVirtualTerrainResources(SDL_GPUDevice* device,
                                           VirtualTerrainTexturingResources& resources) noexcept {
    if (device != nullptr) {
        for (VirtualTerrainTelemetrySlot& slot : resources.telemetrySlots) {
            if (slot.completionFence != nullptr) {
                SDL_ReleaseGPUFence(device, slot.completionFence);
                slot.completionFence = nullptr;
            }
            if (slot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, slot.downloadTransferBuffer);
                slot.downloadTransferBuffer = nullptr;
            }
            slot.pendingHarvest = false;
        }
    }
    releaseGpuTextureChecked(device, resources.albedoRoughnessAtlasTexture);
    releaseGpuTextureChecked(device, resources.normalDetailAtlasTexture);
    releaseGpuBufferChecked(device, resources.virtualPageTableBuffer);
    releaseGpuBufferChecked(device, resources.virtualPageGlobalCoordinatesBuffer);
    releaseGpuBufferChecked(device, resources.physicalPageMetadataBuffer);
    if (resources.ownsDirtyPageWorkListBuffer) {
        releaseGpuBufferChecked(device, resources.dirtyPageWorkListBuffer);
    } else {
        resources.dirtyPageWorkListBuffer = nullptr;
    }
    releaseGpuBufferChecked(device, resources.indirectDispatchAndCountersBuffer);
    releaseGpuBufferChecked(device, resources.stateStorageBuffer);
    resources = {};
}

[[nodiscard]] inline bool ensureVirtualTerrainResourcesAllocated(
    SDL_GPUDevice* device, VirtualTerrainTexturingResources& resources,
    SDL_GPUBuffer* externalDirtyPageWorkListBuffer = nullptr) noexcept {
    if (device == nullptr) {
        return false;
    }
    const bool dirtyListMatches =
        externalDirtyPageWorkListBuffer != nullptr
            ? (!resources.ownsDirtyPageWorkListBuffer &&
               resources.dirtyPageWorkListBuffer == externalDirtyPageWorkListBuffer)
            : (resources.ownsDirtyPageWorkListBuffer && resources.dirtyPageWorkListBuffer != nullptr);
    if (resources.isReady() && dirtyListMatches) {
        return true;
    }

    const std::uint32_t pageTableBytes = virtualTerrainTotalVirtualPageCount * sizeof(std::uint32_t);
    const std::uint32_t pageCoordinatesBytes = virtualTerrainTotalVirtualPageCount * sizeof(glm::ivec2);
    const std::uint32_t physicalMetadataBytes = virtualTerrainPhysicalPoolPageCount * sizeof(glm::uvec4);
    const std::uint32_t dirtyJobsBytes =
        virtualTerrainMaximumDirtyPagesPerFrame * static_cast<std::uint32_t>(sizeof(VirtualTerrainDirtyPageJob));
    const std::uint32_t countersBytes = virtualTerrainCounterWordCount * sizeof(std::uint32_t);
    const std::uint32_t stateUniformBytes = static_cast<std::uint32_t>(sizeof(VirtualTerrainTexturingUniforms));

    constexpr SDL_GPUBufferUsageFlags computeReadWriteFlags =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    if (!resources.hasPersistentResourcesReady()) {
        releaseVirtualTerrainResources(device, resources);

        resources.albedoRoughnessAtlasTexture = createPhysicalAtlasTexture(device);
        resources.normalDetailAtlasTexture = createPhysicalAtlasTexture(device);

        constexpr SDL_GPUBufferUsageFlags pageTableFlags = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                           SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                           SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
        constexpr SDL_GPUBufferUsageFlags indirectCounterFlags = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                                 SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                                 SDL_GPU_BUFFERUSAGE_INDIRECT;

        resources.virtualPageTableBuffer = createStorageBuffer(device, pageTableFlags, pageTableBytes);
        resources.virtualPageGlobalCoordinatesBuffer =
            createStorageBuffer(device, computeReadWriteFlags, pageCoordinatesBytes);
        resources.physicalPageMetadataBuffer =
            createStorageBuffer(device, computeReadWriteFlags, physicalMetadataBytes);
        resources.indirectDispatchAndCountersBuffer = createStorageBuffer(device, indirectCounterFlags, countersBytes);
        resources.stateStorageBuffer = createStorageBuffer(
            device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            stateUniformBytes);

        const SDL_GPUTransferBufferCreateInfo downloadInfo{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = countersBytes,
            .props = 0U,
        };
        bool telemetryBuffersReady = true;
        for (VirtualTerrainTelemetrySlot& slot : resources.telemetrySlots) {
            slot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &downloadInfo);
            slot.completionFence = nullptr;
            slot.pendingHarvest = false;
            telemetryBuffersReady &= (slot.downloadTransferBuffer != nullptr);
        }

        if (!resources.hasPersistentResourcesReady() || !telemetryBuffersReady) {
            releaseVirtualTerrainResources(device, resources);
            return false;
        }
    }

    if (externalDirtyPageWorkListBuffer != nullptr) {
        if (resources.ownsDirtyPageWorkListBuffer) {
            releaseGpuBufferChecked(device, resources.dirtyPageWorkListBuffer);
        }
        resources.dirtyPageWorkListBuffer = externalDirtyPageWorkListBuffer;
        resources.ownsDirtyPageWorkListBuffer = false;
    } else if (!resources.ownsDirtyPageWorkListBuffer || resources.dirtyPageWorkListBuffer == nullptr) {
        resources.dirtyPageWorkListBuffer = createStorageBuffer(device, computeReadWriteFlags, dirtyJobsBytes);
        resources.ownsDirtyPageWorkListBuffer = resources.dirtyPageWorkListBuffer != nullptr;
    }

    if (!resources.isReady()) {
        releaseVirtualTerrainResources(device, resources);
        return false;
    }

    const std::size_t singleAtlasBytes = static_cast<std::size_t>(virtualTerrainPhysicalAtlasWidthTexels) *
                                         static_cast<std::size_t>(virtualTerrainPhysicalAtlasHeightTexels) * 4ULL;
    resources.allocatedGpuBytes =
        2ULL * singleAtlasBytes + pageTableBytes + pageCoordinatesBytes + physicalMetadataBytes +
        (resources.ownsDirtyPageWorkListBuffer ? static_cast<std::size_t>(dirtyJobsBytes) : 0ULL) + countersBytes +
        stateUniformBytes;
    return true;
}

} // namespace derivean::render::virtualTerrainTexturing::detail
