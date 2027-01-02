#pragma once

#include "desktop/schema/DesktopPowerSupplyState.hpp"
#include "device/schema/FramePacingPolicy.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::application {

// Authoritative snapshot of live display refresh, swapchain negotiation, Quiet Laptop Mode state, and rolling
// p95/p99 frame-time pacing jitter exposed to the F3 diagnostics overlay and MCP game_get_state.
struct DesktopFramePacingTelemetry {
    render::device::FramePacingPolicy policy = render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting quietLaptopModeSetting = render::device::QuietLaptopModeSetting::Automatic;
    render::device::QuietThrottleState throttleState = render::device::QuietThrottleState::Active;
    SDL_GPUPresentMode presentMode = SDL_GPU_PRESENTMODE_VSYNC;
    std::uint32_t allowedFramesInFlight = 2U;
    DesktopPowerSupplyState powerSupplyState = DesktopPowerSupplyState::Unknown;
    double detectedDisplayRefreshHertz = 60.0;
    double activeTargetFrameRateHertz = 60.0;
    double frameTimeJitterMilliseconds = 0.0;
    double ninetyFifthPercentileJitterMilliseconds = 0.0;
    double ninetyNinthPercentileJitterMilliseconds = 0.0;
    std::uint32_t jitterSampleCount = 0U;
    bool displayRefreshDetectedFromOperatingSystem = false;
    bool quietLaptopModeActive = false;
    bool hardwareVsyncNativePacing = false;
};

} // namespace derivean::application
