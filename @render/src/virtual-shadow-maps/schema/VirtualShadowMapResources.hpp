#pragma once

#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::virtualShadowMaps {

struct VirtualShadowTelemetryReadbackSlot {
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* pendingFence = nullptr;
    bool inFlight = false;
};

// Persistent GPU allocations for the 4096x4096 D32_FLOAT physical shadow page pool (64 MiB), virtual page table,
// LRU physical page metadata, indirect dirty-page work lists, and triple-buffered async telemetry readback ring.
struct VirtualShadowMapResources {
    SDL_GPUTexture* physicalPagePoolTexture = nullptr;
    SDL_GPUBuffer* virtualPageTableBuffer = nullptr;
    SDL_GPUBuffer* virtualPageGlobalCoordinatesBuffer = nullptr;
    SDL_GPUBuffer* physicalPageMetadataBuffer = nullptr;
    SDL_GPUBuffer* dirtyPageWorkListBuffer = nullptr;
    SDL_GPUBuffer* patchPageDrawPairsBuffer = nullptr;
    SDL_GPUBuffer* indirectDrawAndCountersBuffer = nullptr;
    std::array<VirtualShadowTelemetryReadbackSlot, virtualShadowTelemetryRingSlotCount> telemetryRingSlots{};
    std::size_t allocatedGpuBytes = 0U;
    bool ownsDirtyPageWorkListBuffer = false;
    bool ownsPatchPageDrawPairsBuffer = false;

    [[nodiscard]] bool isComplete() const noexcept {
        return physicalPagePoolTexture != nullptr && virtualPageTableBuffer != nullptr &&
               virtualPageGlobalCoordinatesBuffer != nullptr && physicalPageMetadataBuffer != nullptr &&
               dirtyPageWorkListBuffer != nullptr && patchPageDrawPairsBuffer != nullptr &&
               indirectDrawAndCountersBuffer != nullptr;
    }

    [[nodiscard]] bool hasPersistentResourcesComplete() const noexcept {
        return physicalPagePoolTexture != nullptr && virtualPageTableBuffer != nullptr &&
               virtualPageGlobalCoordinatesBuffer != nullptr && physicalPageMetadataBuffer != nullptr &&
               indirectDrawAndCountersBuffer != nullptr;
    }
};

} // namespace derivean::render::virtualShadowMaps
