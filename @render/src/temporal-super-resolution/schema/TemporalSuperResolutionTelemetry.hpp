#pragma once

#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <cstdint>

namespace derivean::render::temporalSuperResolution {

// Live read-only TSR, dynamic resolution scaling, and 10-frame GPU governor telemetry snapshot.
struct TemporalSuperResolutionTelemetry {
    TemporalResolutionMode mode = TemporalResolutionMode::Native;
    float activeRenderScale = 1.0f;
    float targetRenderScale = 1.0f;
    std::uint32_t internalWidthPixels = 0U;
    std::uint32_t internalHeightPixels = 0U;
    std::uint32_t displayWidthPixels = 0U;
    std::uint32_t displayHeightPixels = 0U;
    double slidingAverageGpuMilliseconds = 0.0;
    double lastFrameGpuMilliseconds = 0.0;
    std::uint32_t jitterPhaseIndex = 0U;
    std::uint32_t jitterPhaseCount = 8U;
    std::uint32_t accumulatedFrameCount = 0U;
    std::uint32_t textureAllocationCount = 0U;
    bool historyValid = false;
};

} // namespace derivean::render::temporalSuperResolution
