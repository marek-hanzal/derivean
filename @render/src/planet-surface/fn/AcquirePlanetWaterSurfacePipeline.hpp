#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetWaterSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice,
    SDL_GPUTextureFormat requestedColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID);

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireOpaqueDepthCopyPipeline(
    const device::GraphicsDevice& graphicsDevice,
    SDL_GPUTextureFormat colorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);

} // namespace derivean::render::world
