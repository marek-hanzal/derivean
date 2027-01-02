#pragma once

#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

namespace derivean::render::temporalSuperResolution {

// Per-frame caller configuration for Temporal Super-Resolution, DRS, and the live FPS governor.
struct TemporalSuperResolutionSettings {
    TemporalResolutionMode mode = TemporalResolutionMode::Native;
    float fixedRenderScale = defaultFixedTemporalRenderScale;
    float sharpeningStrength = defaultTemporalSharpeningStrength;
    double activeTargetFrameRateHertz = 0.0;
    bool resetHistoryRequested = false;
};

} // namespace derivean::render::temporalSuperResolution
