#pragma once

#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"
#include "ui/diagnostics/schema/PerformanceFrameRingBuffer.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayLines.hpp"

#include <chrono>
#include <cstdint>

namespace derivean::application::ui {

struct PerformanceOverlayState {
    PerformanceFrameRingBuffer ringBuffer{};
    std::chrono::steady_clock::time_point lastFrameSubmittedClock{};
    bool hasLastFrameSubmittedClock = false;
    double lastOverlayAndSubmitMilliseconds = 0.0;
    std::uint64_t lastDomRefreshNanoseconds = 0U;
    bool needsImmediateDomRefresh = true;
    std::uint32_t archetypeDelaunayTriangleHint = 0U;
    bool lastContextSurfaceModeActive = false;
    bool lastContextHasPlanet = false;
    bool lastContextClayGeometryMode = false;
    std::uint64_t lastContextPlanetSeed = 0U;
    std::uint32_t lastContextRenderWidthPixels = 0U;
    std::uint32_t lastContextRenderHeightPixels = 0U;
    std::uint32_t lastContextInternalRenderWidthPixels = 0U;
    std::uint32_t lastContextInternalRenderHeightPixels = 0U;
    render::temporalSuperResolution::TemporalResolutionMode lastContextTemporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Native;
    DesktopFramePacingTelemetry framePacingTelemetry{};
    DesktopDisplayOutputTelemetry displayOutputTelemetry{};
    DesktopDisplayOutputTelemetry lastContextDisplayOutputTelemetry{};
    engine::frameProfiler::FrameProfilerSnapshot frameProfilerSnapshot{};
    bool lastContextProfilerHasSamples = false;
    render::device::FramePacingPolicy lastContextFramePacingPolicy =
        render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietThrottleState lastContextQuietThrottleState = render::device::QuietThrottleState::Active;
    double lastContextDetectedRefreshHertz = 60.0;
    double lastContextActiveTargetHertz = 60.0;
    bool lastContextQuietLaptopModeActive = false;
    bool hasCachedResolutionModeControls = false;
    render::temporalSuperResolution::TemporalResolutionMode cachedControlTemporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Native;
    int cachedControlFixedScalePercent = 100;
    bool hasCachedFramePacingControls = false;
    render::device::FramePacingPolicy cachedControlFramePacingPolicy =
        render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting cachedControlQuietLaptopModeSetting =
        render::device::QuietLaptopModeSetting::Automatic;
    render::device::HighDynamicRangePreference cachedControlHighDynamicRangePreference =
        render::device::HighDynamicRangePreference::Automatic;
    bool cachedControlAudioEnabled = true;
    PerformanceOverlayLines displayedLines{};
};

} // namespace derivean::application::ui
