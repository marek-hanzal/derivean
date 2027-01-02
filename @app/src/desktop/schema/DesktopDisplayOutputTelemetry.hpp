#pragma once

#include "device/schema/DisplayOutputMode.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::application {

// Authoritative snapshot of live HDR swapchain composition, texture format, display headroom, and paper-white/peak
// luminance bounds exposed to the F3 diagnostics overlay and MCP game_get_state.
struct DesktopDisplayOutputTelemetry {
    render::device::HighDynamicRangePreference preference = render::device::HighDynamicRangePreference::Automatic;
    render::device::DisplayOutputMode activeOutputMode = render::device::DisplayOutputMode::StandardDynamicRange;
    SDL_GPUSwapchainComposition swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
    SDL_GPUTextureFormat swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    float displayHdrHeadroom = 1.0f;
    float sdrPaperWhiteNits = 200.0f;
    float displayPeakLuminanceNits = 200.0f;
    bool displayHdrCapable = false;
    bool supportsHdrExtendedLinear = false;
    bool supportsHdr10St2084 = false;

    bool operator==(const DesktopDisplayOutputTelemetry&) const = default;
};

} // namespace derivean::application
