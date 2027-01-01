#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>

namespace derivean::render::adaptiveTerrain {

struct AdaptiveTerrainResources {
    SDL_GPUBuffer* nodeQueueBufferA = nullptr;
    SDL_GPUBuffer* nodeQueueBufferB = nullptr;
    SDL_GPUBuffer* leafPatchNodesBuffer = nullptr;
    SDL_GPUBuffer* quadtreeCountersBuffer = nullptr;
    SDL_GPUBuffer* patchVerticesBuffer = nullptr;
    SDL_GPUBuffer* staticPatchIndexBuffer = nullptr;
    std::size_t allocatedGpuBytes = 0U;

    [[nodiscard]] bool isComplete() const noexcept {
        return nodeQueueBufferA != nullptr && nodeQueueBufferB != nullptr && leafPatchNodesBuffer != nullptr &&
               quadtreeCountersBuffer != nullptr && patchVerticesBuffer != nullptr && staticPatchIndexBuffer != nullptr;
    }
};

} // namespace derivean::render::adaptiveTerrain
