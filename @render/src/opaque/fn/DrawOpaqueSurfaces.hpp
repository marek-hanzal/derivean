#pragma once
#include "device/service/GraphicsDevice.hpp"
#include "opaque/schema/OpaqueSurface.hpp"
#include <span>

namespace derivean::render {
// Draw independent, disjoint views onto an initialized UNORM color target of the device's swapchain format.
// The caller owns submission or cancellation of the command buffer. The device owns the D32 attachment.
[[nodiscard]] bool drawOpaqueSurfaces(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                      SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                      std::span<const OpaqueSurface> surfaces);
} // namespace derivean::render
