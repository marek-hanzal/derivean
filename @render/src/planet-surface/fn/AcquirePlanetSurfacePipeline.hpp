#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::render::world {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice, bool sky,
    SDL_GPUTextureFormat requestedColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID);

} // namespace derivean::render::world
