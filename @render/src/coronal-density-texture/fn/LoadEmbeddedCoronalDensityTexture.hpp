#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUTexture* loadEmbeddedCoronalDensityTexture(SDL_GPUDevice* graphicsDevice);

} // namespace derivean::render::world
