#pragma once

#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::render::virtualTerrainTexturing {

struct VirtualTerrainTelemetrySlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* completionFence = nullptr;
    std::uint64_t invalidationEpoch = 0U;
    std::uint32_t submittedFrameIndex = 0U;
    bool includesCompressedBatch = false;
    bool pendingHarvest = false;
};

struct VirtualTerrainTexturingResources {
    // Physical page pool: two 3584x2048 textures (448 x 128x128 border-padded pages):
    // BC7_RGBA_UNORM (14.00 MiB total) when hardware-supported, or RGBA8_UNORM fallback (56.00 MiB total).
    SDL_GPUTexture* albedoRoughnessAtlasTexture = nullptr;
    SDL_GPUTexture* normalDetailAtlasTexture = nullptr;
    SDL_GPUTextureFormat physicalAtlasFormat = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    bool compressedAtlasEnabled = false;

    // Persistent scratch & BC7 compression staging resources (allocated strictly once when compressedAtlasEnabled).
    SDL_GPUTexture* scratchAlbedoRoughnessTexture = nullptr;
    SDL_GPUTexture* scratchNormalDetailTexture = nullptr;
    SDL_GPUBuffer* compressedBlocksBuffer = nullptr;
    SDL_GPUTransferBuffer* compressedUploadTransferBuffer = nullptr;
    std::unique_ptr<std::uint8_t[]> compressedCpuUploadStagingBytes{};

    SDL_GPUBuffer* virtualPageTableBuffer = nullptr;
    SDL_GPUBuffer* virtualPageGlobalCoordinatesBuffer = nullptr;
    SDL_GPUBuffer* physicalPageMetadataBuffer = nullptr;
    SDL_GPUBuffer* dirtyPageWorkListBuffer = nullptr;
    SDL_GPUBuffer* indirectDispatchAndCountersBuffer = nullptr;
    SDL_GPUBuffer* stateStorageBuffer = nullptr;

    std::array<VirtualTerrainTelemetrySlot, virtualTerrainTelemetryRingSlotCount> telemetrySlots{};
    std::size_t physicalAtlasGpuBytes = 0U;
    std::size_t scratchAndStagingGpuBytes = 0U;
    std::size_t allocatedGpuBytes = 0U;
    std::uint64_t allocationCount = 0U;
    bool ownsDirtyPageWorkListBuffer = false;

    [[nodiscard]] bool isReady() const noexcept {
        return hasPersistentResourcesReady() && dirtyPageWorkListBuffer != nullptr;
    }

    [[nodiscard]] bool hasPersistentResourcesReady() const noexcept {
        const bool basePersistentReady = albedoRoughnessAtlasTexture != nullptr &&
                                         normalDetailAtlasTexture != nullptr && virtualPageTableBuffer != nullptr &&
                                         virtualPageGlobalCoordinatesBuffer != nullptr &&
                                         physicalPageMetadataBuffer != nullptr &&
                                         indirectDispatchAndCountersBuffer != nullptr && stateStorageBuffer != nullptr;
        if (!basePersistentReady) {
            return false;
        }
        if (!compressedAtlasEnabled) {
            return true;
        }
        return scratchAlbedoRoughnessTexture != nullptr && scratchNormalDetailTexture != nullptr &&
               compressedBlocksBuffer != nullptr && compressedUploadTransferBuffer != nullptr &&
               compressedCpuUploadStagingBytes != nullptr;
    }
};

} // namespace derivean::render::virtualTerrainTexturing
