#pragma once

#include "device/schema/DisplayOutputMode.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {

// Negotiated swapchain composition, pixel format, active display transform mode, and physical luminance bounds.
struct SwapchainColorSpaceConfiguration {
    HighDynamicRangePreference preference = HighDynamicRangePreference::Automatic;
    SDL_GPUSwapchainComposition swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
    SDL_GPUTextureFormat swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    DisplayOutputMode activeOutputMode = DisplayOutputMode::StandardDynamicRange;
    float displayHdrHeadroom = 1.0f;
    float sdrPaperWhiteNits = 200.0f;
    float displayPeakLuminanceNits = 200.0f;
    bool displayHdrCapable = false;

    bool operator==(const SwapchainColorSpaceConfiguration&) const = default;
};

} // namespace derivean::render::device
