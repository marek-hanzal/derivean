#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <cstddef>

namespace derivean::render::world {

[[nodiscard]] SDL_GPUTexture* loadEmbeddedSkyTexture(const device::GraphicsDevice& graphicsDevice,
                                                     engine::stringIdentifier::CompileTimeStringIdentifier resourcePath,
                                                     int maximumWidthPixels,
                                                     std::size_t* allocatedByteCountOut = nullptr);

} // namespace derivean::render::world
