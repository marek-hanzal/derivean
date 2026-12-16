#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::world {

// Bakes the physically computed 3D Milky Way radiative-transfer model once on the GPU
// into a 2048x1024 RGBA16F equirectangular texture (rgb = linear radiance, a = dust transmittance).
[[nodiscard]] SDL_GPUTexture* bakeComputedMilkyWayTexture(const device::GraphicsDevice& graphicsDevice);

} // namespace derivean::render::world
