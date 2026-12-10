#pragma once

#include <SDL3/SDL_gpu.h>
#include <glm/vec2.hpp>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::world {
class PlanetSurfaceRenderer;
}

namespace derivean::application::test {

[[nodiscard]] bool verifySurfaceFlightControls();
[[nodiscard]] bool verifySurfaceTeleport(render::device::GraphicsDevice& graphicsDevice,
                                         render::world::PlanetSurfaceRenderer& renderer, SDL_GPUTexture* color,
                                         SDL_GPUTexture* depth, glm::uvec2 sizePixels);

} // namespace derivean::application::test
