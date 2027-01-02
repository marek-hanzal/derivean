#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::adaptiveTerrain {

struct AdaptiveTerrainPipelineSet {
    SDL_GPUComputePipeline* subdivideQuadtreePipeline = nullptr;
    SDL_GPUComputePipeline* compactQuadtreeLevelPipeline = nullptr;
    SDL_GPUComputePipeline* buildPatchVerticesPipeline = nullptr;
    SDL_GPUGraphicsPipeline* visibilityPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return subdivideQuadtreePipeline != nullptr && compactQuadtreeLevelPipeline != nullptr &&
               buildPatchVerticesPipeline != nullptr && visibilityPipeline != nullptr;
    }
};

} // namespace derivean::render::adaptiveTerrain
