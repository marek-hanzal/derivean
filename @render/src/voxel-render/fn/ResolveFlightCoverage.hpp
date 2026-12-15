#pragma once
#include "voxel-render/schema/FlightCoverageAtlas.hpp"

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
[[nodiscard]] bool resolveFlightCoverage(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                         SDL_GPUTexture* image, const FlightCoverageAtlas& atlas);
} // namespace derivean::render
