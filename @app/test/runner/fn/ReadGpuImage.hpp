#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"

#include <functional>

namespace derivean::application::test {

using RecordGpuImage = std::function<bool(SDL_GPUCommandBuffer*, SDL_GPUTexture*)>;

// Read the same target format and channel layout used by a presented desktop frame.
[[nodiscard]] PresentedFrame::Surface readGpuImage(render::device::GraphicsDevice& graphics, std::uint32_t width,
                                                   std::uint32_t height, SDL_FColor background,
                                                   const RecordGpuImage& record);

} // namespace derivean::application::test
