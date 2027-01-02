#pragma once

#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>

namespace derivean::render::virtualTerrainTexturing {

struct VirtualTerrainTelemetrySlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* completionFence = nullptr;
    bool pendingHarvest = false;
};

struct VirtualTerrainTexturingResources {
    // Physical page pool: two RGBA8_UNORM 3584x2048 textures (448 x 128x128 border-padded pages, 56.00 MiB total).
    SDL_GPUTexture* albedoRoughnessAtlasTexture = nullptr;
    SDL_GPUTexture* normalDetailAtlasTexture = nullptr;

    SDL_GPUBuffer* virtualPageTableBuffer = nullptr;
    SDL_GPUBuffer* virtualPageGlobalCoordinatesBuffer = nullptr;
    SDL_GPUBuffer* physicalPageMetadataBuffer = nullptr;
    SDL_GPUBuffer* dirtyPageWorkListBuffer = nullptr;
    SDL_GPUBuffer* indirectDispatchAndCountersBuffer = nullptr;
    SDL_GPUBuffer* stateStorageBuffer = nullptr;

    std::array<VirtualTerrainTelemetrySlot, virtualTerrainTelemetryRingSlotCount> telemetrySlots{};
    std::size_t allocatedGpuBytes = 0U;
    bool ownsDirtyPageWorkListBuffer = false;

    [[nodiscard]] bool isReady() const noexcept {
        return albedoRoughnessAtlasTexture != nullptr && normalDetailAtlasTexture != nullptr &&
               virtualPageTableBuffer != nullptr && virtualPageGlobalCoordinatesBuffer != nullptr &&
               physicalPageMetadataBuffer != nullptr && dirtyPageWorkListBuffer != nullptr &&
               indirectDispatchAndCountersBuffer != nullptr && stateStorageBuffer != nullptr;
    }

    [[nodiscard]] bool hasPersistentResourcesReady() const noexcept {
        return albedoRoughnessAtlasTexture != nullptr && normalDetailAtlasTexture != nullptr &&
               virtualPageTableBuffer != nullptr && virtualPageGlobalCoordinatesBuffer != nullptr &&
               physicalPageMetadataBuffer != nullptr && indirectDispatchAndCountersBuffer != nullptr &&
               stateStorageBuffer != nullptr;
    }
};

} // namespace derivean::render::virtualTerrainTexturing
