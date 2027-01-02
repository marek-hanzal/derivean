#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <cstddef>
#include <string_view>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUTexture* loadEmbeddedSkyTexture(const device::GraphicsDevice& graphicsDevice,
                                                     std::string_view resourcePath, int maximumWidthPixels,
                                                     std::size_t* allocatedByteCountOut = nullptr);

} // namespace derivean::render::world
