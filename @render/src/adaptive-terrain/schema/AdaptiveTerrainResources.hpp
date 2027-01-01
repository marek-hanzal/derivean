#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>

namespace derivean::render::adaptiveTerrain {

// Per-in-flight-frame transient GPU buffers (triple-buffered so Frame N+1/N+2 never overwrite Frame N on GPU!).
struct AdaptiveTerrainFrameSlot {
    SDL_GPUBuffer* nodeQueueBufferA = nullptr;
    SDL_GPUBuffer* nodeQueueBufferB = nullptr;
    SDL_GPUBuffer* leafPatchNodesBuffer = nullptr;
    SDL_GPUBuffer* quadtreeCountersBuffer = nullptr;
    SDL_GPUBuffer* patchVerticesBuffer = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return nodeQueueBufferA != nullptr && nodeQueueBufferB != nullptr && leafPatchNodesBuffer != nullptr &&
               quadtreeCountersBuffer != nullptr && patchVerticesBuffer != nullptr;
    }
};

struct AdaptiveTerrainResources {
    std::array<AdaptiveTerrainFrameSlot, adaptiveTerrainFrameSlotCount> frameSlots{};
    SDL_GPUBuffer* staticPatchIndexBuffer = nullptr;
    std::size_t allocatedGpuBytes = 0U;

    [[nodiscard]] bool isComplete() const noexcept {
        if (staticPatchIndexBuffer == nullptr) {
            return false;
        }
        for (const AdaptiveTerrainFrameSlot& slot : frameSlots) {
            if (!slot.isComplete()) {
                return false;
            }
        }
        return true;
    }
};

} // namespace derivean::render::adaptiveTerrain
