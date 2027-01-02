#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>

namespace derivean::render::adaptiveTerrain {

// Per-in-flight-frame transient GPU buffers (double-buffered matching SDL_GPU's 2 frames-in-flight so Frame N+1
// compute subdivision/synthesis never stalls on or overwrites Frame N visibility/shadow draws on GPU).
struct AdaptiveTerrainFrameSlot {
    SDL_GPUBuffer* nodeQueueBufferA = nullptr;
    SDL_GPUBuffer* nodeQueueBufferB = nullptr;
    SDL_GPUBuffer* nodeDecisionsBuffer = nullptr;
    SDL_GPUBuffer* leafPatchNodesBuffer = nullptr;
    SDL_GPUBuffer* quadtreeCountersBuffer = nullptr;
    SDL_GPUBuffer* indirectDispatchBufferEven = nullptr;
    SDL_GPUBuffer* indirectDispatchBufferOdd = nullptr;
    SDL_GPUBuffer* patchVerticesBuffer = nullptr;
    SDL_GPUBuffer* patchQuantizationBoundsBuffer = nullptr;
    SDL_GPUBuffer* hardwareVisibleLeafIndicesBuffer = nullptr;
    SDL_GPUBuffer* softwareVisibleLeafIndicesBuffer = nullptr;
    SDL_GPUBuffer* rasterQueueIndirectCommandsBuffer = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return nodeQueueBufferA != nullptr && nodeQueueBufferB != nullptr && nodeDecisionsBuffer != nullptr &&
               leafPatchNodesBuffer != nullptr && quadtreeCountersBuffer != nullptr &&
               indirectDispatchBufferEven != nullptr && indirectDispatchBufferOdd != nullptr &&
               patchVerticesBuffer != nullptr && patchQuantizationBoundsBuffer != nullptr &&
               hardwareVisibleLeafIndicesBuffer != nullptr && softwareVisibleLeafIndicesBuffer != nullptr &&
               rasterQueueIndirectCommandsBuffer != nullptr;
    }
};

struct AdaptiveTerrainResources {
    std::array<AdaptiveTerrainFrameSlot, adaptiveTerrainFrameSlotCount> frameSlots{};
    SDL_GPUBuffer* staticPatchIndexBuffer = nullptr;
    SDL_GPUBuffer* dummyIndirectDispatchBuffer = nullptr;
    SDL_GPUTexture* fallbackHiZTexture = nullptr;
    std::size_t allocatedGpuBytes = 0U;

    [[nodiscard]] bool isComplete() const noexcept {
        if (staticPatchIndexBuffer == nullptr || dummyIndirectDispatchBuffer == nullptr ||
            fallbackHiZTexture == nullptr) {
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
