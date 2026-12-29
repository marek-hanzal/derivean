#pragma once

#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::archetypeFluid {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireOpaqueFluidPipeline(const device::GraphicsDevice& graphicsDevice,
                                                                  SDL_GPUTextureFormat requestedColorFormat);

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireOpaqueFluidDepthPipeline(const device::GraphicsDevice& graphicsDevice,
                                                                       world::SurfaceDepthPassMode depthPassMode);

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireTranslucentFluidPipeline(const device::GraphicsDevice& graphicsDevice,
                                                                       SDL_GPUTextureFormat requestedColorFormat);

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireOpaqueSceneDownsamplePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat);

} // namespace derivean::render::archetypeFluid
