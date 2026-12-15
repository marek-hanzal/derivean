#pragma once
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render {
struct FlightCoverageAtlas {
    FlightCoveragePlan plan;
    std::shared_ptr<SDL_GPUTexture> samples;
    std::shared_ptr<SDL_GPUTexture> depth;
    std::shared_ptr<SDL_GPUTexture> background;
    std::shared_ptr<SDL_GPUSampler> sampler;
    SDL_GPUTextureFormat format = SDL_GPU_TEXTUREFORMAT_INVALID;
};
} // namespace derivean::render
