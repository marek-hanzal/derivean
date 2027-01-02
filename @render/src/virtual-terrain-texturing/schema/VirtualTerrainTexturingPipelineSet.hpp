#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::virtualTerrainTexturing {

struct VirtualTerrainTexturingPipelineSet {
    SDL_GPUComputePipeline* preparePagesPipeline = nullptr;
    SDL_GPUComputePipeline* markPagesPipeline = nullptr;
    SDL_GPUComputePipeline* allocatePagesPipeline = nullptr;
    SDL_GPUComputePipeline* bakeDirtyPagesPipeline = nullptr;
    SDL_GPUComputePipeline* compressDirtyPagesBc7Pipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return preparePagesPipeline != nullptr && markPagesPipeline != nullptr && allocatePagesPipeline != nullptr &&
               bakeDirtyPagesPipeline != nullptr && compressDirtyPagesBc7Pipeline != nullptr;
    }
};

} // namespace derivean::render::virtualTerrainTexturing
