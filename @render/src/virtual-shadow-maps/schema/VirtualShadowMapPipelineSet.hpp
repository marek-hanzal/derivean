#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::virtualShadowMaps {

struct VirtualShadowMapPipelineSet {
    SDL_GPUComputePipeline* preparePagesPipeline = nullptr;
    SDL_GPUComputePipeline* markPagesPipeline = nullptr;
    SDL_GPUComputePipeline* allocatePagesPipeline = nullptr;
    SDL_GPUComputePipeline* cullAdaptivePatchesPipeline = nullptr;
    SDL_GPUGraphicsPipeline* clearDirtyPagesPipeline = nullptr;
    SDL_GPUGraphicsPipeline* renderDirtyPagesPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return preparePagesPipeline != nullptr && markPagesPipeline != nullptr && allocatePagesPipeline != nullptr &&
               cullAdaptivePatchesPipeline != nullptr && clearDirtyPagesPipeline != nullptr &&
               renderDirtyPagesPipeline != nullptr;
    }
};

} // namespace derivean::render::virtualShadowMaps
