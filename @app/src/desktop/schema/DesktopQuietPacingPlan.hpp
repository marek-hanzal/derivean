#pragma once

#include "device/schema/FramePacingPolicy.hpp"

#include <cstdint>

namespace derivean::application {

// Resolved per-frame pacing and Quiet Laptop Mode throttling directives for the desktop main loop.
struct DesktopQuietPacingPlan {
    render::device::QuietThrottleState throttleState = render::device::QuietThrottleState::Active;
    double unthrottledActiveTargetHertz = 60.0;
    double activeTargetFrameRateHertz = 60.0;
    std::uint64_t targetFrameIntervalNanoseconds = 16'666'667ULL;
    int idleWaitTimeoutMilliseconds = 16;
    bool suspendGpuDrawing = false;
    bool quietLaptopModeActive = false;
    bool usePrecisionSoftwarePacer = false;
    bool useEventDrivenThrottleWait = false;
    bool hardwareVsyncNativePacing = false;
};

} // namespace derivean::application
