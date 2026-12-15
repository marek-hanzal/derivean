#pragma once
#include "opaque/fn/OpaquePass.hpp"

namespace derivean::render {
enum class FlightVoxelPass { boundary, composite };

[[nodiscard]] SDL_GPUGraphicsPipeline* createVoxelPipeline(const device::GraphicsDevice& graphics, DepthOrder order);
[[nodiscard]] SDL_GPUGraphicsPipeline* createFlightVoxelPipeline(const device::GraphicsDevice& graphics,
                                                                 FlightVoxelPass stage, bool packed);
} // namespace derivean::render
