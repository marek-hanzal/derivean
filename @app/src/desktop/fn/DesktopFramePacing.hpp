#pragma once

#include "desktop/schema/DesktopFramePacingDecision.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "planet/schema/PlanetFrame.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>

namespace derivean::application {

inline constexpr auto runningSnapshotRedrawInterval = std::chrono::milliseconds(250);

// Decouples background Deep-Time step progress redraws (4 Hz) from immediate interactive UI, camera,
// phase-transition, and completed-map updates (0 ms latency).
[[nodiscard]] inline DesktopFramePacingDecision evaluateDesktopFramePacing(
    const PlanetFrame* prepared, const engine::planetRun::Status& currentStatus,
    const engine::planetView::View& currentView, bool currentFastGenerationMode, std::uint64_t currentSurfaceRevision,
    bool currentInspectorVisible, bool completedMapReady, bool pendingSurfaceStreaming, bool pendingGlobeTileStreaming,
    std::chrono::steady_clock::time_point nowClock, std::chrono::steady_clock::time_point lastRunningSnapshotRedraw,
    bool hasLastRunningSnapshotRedraw, bool currentPerformanceOverlayVisible = false,
    bool currentClayGeometryMode = false,
    render::temporalSuperResolution::TemporalResolutionMode currentTemporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Auto60FramesPerSecond,
    float currentTemporalFixedRenderScale = render::temporalSuperResolution::defaultFixedTemporalRenderScale,
    render::device::FramePacingPolicy currentFramePacingPolicy =
        render::device::FramePacingPolicy::AdaptiveDisplayRefresh,
    render::device::QuietLaptopModeSetting currentQuietLaptopModeSetting =
        render::device::QuietLaptopModeSetting::Automatic,
    render::device::HighDynamicRangePreference currentHighDynamicRangePreference =
        render::device::HighDynamicRangePreference::Automatic) noexcept {
    const bool immediateStateChange =
        completedMapReady || prepared == nullptr || prepared->status.runIdentity != currentStatus.runIdentity ||
        prepared->status.phase != currentStatus.phase || prepared->status.targetStep != currentStatus.targetStep ||
        prepared->status.error != currentStatus.error || prepared->view != currentView ||
        prepared->fastGenerationMode != currentFastGenerationMode ||
        prepared->surface.surfaceRevision != currentSurfaceRevision ||
        prepared->inspectorVisible != currentInspectorVisible ||
        prepared->performanceOverlayVisible != currentPerformanceOverlayVisible ||
        prepared->clayGeometryMode != currentClayGeometryMode ||
        prepared->temporalResolutionMode != currentTemporalResolutionMode ||
        prepared->temporalFixedRenderScale != currentTemporalFixedRenderScale ||
        prepared->framePacingPolicy != currentFramePacingPolicy ||
        prepared->quietLaptopModeSetting != currentQuietLaptopModeSetting ||
        prepared->highDynamicRangePreference != currentHighDynamicRangePreference || pendingSurfaceStreaming ||
        pendingGlobeTileStreaming;
    if (immediateStateChange) {
        return {.shouldRedraw = true, .runningSnapshotDeferred = false, .deferredWaitMilliseconds = 0};
    }

    const bool snapshotChanged = prepared->status.snapshot != currentStatus.snapshot;
    if (!snapshotChanged) {
        return {.shouldRedraw = false, .runningSnapshotDeferred = false, .deferredWaitMilliseconds = 16};
    }

    const bool steadyRunningProgressOnly = prepared->status.phase == engine::planetRun::Phase::running &&
                                           currentStatus.phase == engine::planetRun::Phase::running;
    if (!steadyRunningProgressOnly) {
        return {.shouldRedraw = true, .runningSnapshotDeferred = false, .deferredWaitMilliseconds = 0};
    }

    if (!hasLastRunningSnapshotRedraw || (nowClock - lastRunningSnapshotRedraw) >= runningSnapshotRedrawInterval) {
        return {.shouldRedraw = true, .runningSnapshotDeferred = false, .deferredWaitMilliseconds = 0};
    }

    const auto remaining = std::chrono::duration_cast<std::chrono::milliseconds>(
        runningSnapshotRedrawInterval - (nowClock - lastRunningSnapshotRedraw));
    const int waitMilliseconds = std::clamp(static_cast<int>(remaining.count()), 1, 16);
    return {.shouldRedraw = false, .runningSnapshotDeferred = true, .deferredWaitMilliseconds = waitMilliseconds};
}

} // namespace derivean::application
