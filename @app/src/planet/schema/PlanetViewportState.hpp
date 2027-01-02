#pragma once

#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "planet-view/schema/View.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <cstdint>

namespace derivean::application {

struct PlanetViewportState {
    engine::planetView::View view{};
    std::uint64_t viewRunIdentity = 0U;
    bool inspectorVisible = false;
    bool performanceOverlayVisible = false;
    bool clayGeometryMode = false;
    bool guideVisible = false;
    bool fastGenerationMode = true;
    render::temporalSuperResolution::TemporalResolutionMode temporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Auto60FramesPerSecond;
    float temporalFixedRenderScale = render::temporalSuperResolution::defaultFixedTemporalRenderScale;
    render::device::FramePacingPolicy framePacingPolicy = render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting quietLaptopModeSetting = render::device::QuietLaptopModeSetting::Automatic;
    render::device::HighDynamicRangePreference highDynamicRangePreference =
        render::device::HighDynamicRangePreference::Automatic;
    DesktopFramePacingTelemetry framePacingTelemetry{};
    DesktopDisplayOutputTelemetry displayOutputTelemetry{};
    engine::frameProfiler::FrameProfilerSnapshot frameProfilerSnapshot{};
    std::uint32_t widthPixels = 1440U;
    std::uint32_t heightPixels = 900U;
    float pixelDensity = 1.0f;
};

} // namespace derivean::application
