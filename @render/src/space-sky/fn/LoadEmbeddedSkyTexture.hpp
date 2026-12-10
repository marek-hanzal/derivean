#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <string_view>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUTexture* loadEmbeddedSkyTexture(const device::GraphicsDevice& graphicsDevice,
                                                     std::string_view resourcePath, int maximumWidthPixels);

} // namespace derivean::render::world
