#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::render::world {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(const device::GraphicsDevice& graphicsDevice,
                                                                    bool sky);

} // namespace derivean::render::world
