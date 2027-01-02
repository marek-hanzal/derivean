#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::adaptiveTerrain {

struct AdaptiveTerrainPipelineSet {
    SDL_GPUComputePipeline* subdivideQuadtreePipeline = nullptr;
    SDL_GPUComputePipeline* compactQuadtreeLevelPipeline = nullptr;
    SDL_GPUComputePipeline* buildPatchVerticesPipeline = nullptr;
    SDL_GPUComputePipeline* classifyRasterQueuesPipeline = nullptr;
    SDL_GPUComputePipeline* clearSoftwareVisibilityPipeline = nullptr;
    SDL_GPUComputePipeline* softwareRasterizePipeline = nullptr;
    SDL_GPUGraphicsPipeline* visibilityPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return subdivideQuadtreePipeline != nullptr && compactQuadtreeLevelPipeline != nullptr &&
               buildPatchVerticesPipeline != nullptr && classifyRasterQueuesPipeline != nullptr &&
               clearSoftwareVisibilityPipeline != nullptr && softwareRasterizePipeline != nullptr &&
               visibilityPipeline != nullptr;
    }
};

} // namespace derivean::render::adaptiveTerrain
