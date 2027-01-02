#pragma once

#include "device/schema/FramePacingPolicy.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::device {

// Negotiated swapchain presentation parameters applied to a claimed SDL_GPUDevice window.
struct SwapchainPacingConfiguration {
    FramePacingPolicy policy = FramePacingPolicy::AdaptiveDisplayRefresh;
    SDL_GPUPresentMode presentMode = SDL_GPU_PRESENTMODE_VSYNC;
    std::uint32_t allowedFramesInFlight = 2U;
    bool tearFree = true;

    bool operator==(const SwapchainPacingConfiguration&) const = default;
};

} // namespace derivean::render::device
