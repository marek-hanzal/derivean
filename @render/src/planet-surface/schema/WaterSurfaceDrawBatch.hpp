#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

struct WaterSurfaceDrawBatch {
    SDL_GPUBuffer* storageBuffer = nullptr;
    std::uint32_t interiorWaterChunkCount = 0U;
    std::uint32_t interiorWaterOffsetWords = 0U;
    std::uint32_t shorelineWaterChunkCount = 0U;
    std::uint32_t shorelineWaterOffsetWords = 0U;
    PlanetSurfaceUniforms uniforms{};
};

} // namespace derivean::render::world
