#pragma once
#include "opaque/fn/OpaquePass.hpp"

namespace derivean::render {
[[nodiscard]] SDL_GPUGraphicsPipeline* createVoxelPipeline(const device::GraphicsDevice& graphics, DepthOrder order,
                                                           bool composite);
[[nodiscard]] SDL_GPUGraphicsPipeline* createPagePipeline(const device::GraphicsDevice& graphics);
} // namespace derivean::render
