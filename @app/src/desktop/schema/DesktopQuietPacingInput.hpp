#pragma once

#include "desktop/schema/DesktopPowerSupplyState.hpp"
#include "device/schema/FramePacingPolicy.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::application {

// Inputs to the pure Quiet Laptop Mode and VRR/ProMotion target frame-rate evaluator.
struct DesktopQuietPacingInput {
    render::device::FramePacingPolicy policy = render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting quietLaptopModeSetting = render::device::QuietLaptopModeSetting::Automatic;
    SDL_GPUPresentMode presentMode = SDL_GPU_PRESENTMODE_VSYNC;
    double detectedDisplayRefreshHertz = 60.0;
    DesktopPowerSupplyState powerSupplyState = DesktopPowerSupplyState::Unknown;
    bool windowMinimizedOrHidden = false;
    bool windowFocused = true;
    bool windowOccluded = false;
    bool modalOrMenuOpen = false;
    bool interactiveInputRecentlyReceived = false;
    bool mcpConnected = false;
};

} // namespace derivean::application
