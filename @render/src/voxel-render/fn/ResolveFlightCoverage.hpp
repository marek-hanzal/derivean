#pragma once
#include "voxel-render/schema/FlightCoverageAtlas.hpp"
#include <array>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
[[nodiscard]] bool resolveFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                       SDL_GPUTexture* image, SDL_Rect viewport, SDL_GPUTextureSamplerBinding color,
                                       const std::array<float, 4>& inverseSize);
[[nodiscard]] bool resolveFlightCoverage(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                         SDL_GPUTexture* image, const FlightCoverageAtlas& atlas);
} // namespace derivean::render
