#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetWaterSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice,
    SDL_GPUTextureFormat requestedColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID);

} // namespace derivean::render::world
