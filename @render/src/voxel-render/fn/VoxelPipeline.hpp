#pragma once
#include "opaque/fn/OpaquePass.hpp"

namespace derivean::render {
[[nodiscard]] SDL_GPUGraphicsPipeline* createVoxelPipeline(const device::GraphicsDevice& graphics, DepthOrder order);
[[nodiscard]] SDL_GPUGraphicsPipeline* createFlightVoxelPipeline(const device::GraphicsDevice& graphics, bool packed);
} // namespace derivean::render
