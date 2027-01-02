#pragma once

#include "desktop/schema/DesktopScene.hpp"
#include "frame-profiler/service/FrameProfiler.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <chrono>
#include <cstdint>

namespace derivean::application::detail {

[[nodiscard]] inline std::chrono::steady_clock::time_point recordDesktopPerformanceBeforeOverlay(
    ui::DiagnosticHud& desktop, const DesktopScene* scene, std::uint32_t renderWidthPixels,
    std::uint32_t renderHeightPixels, double prepareMilliseconds, std::chrono::steady_clock::time_point encodeStarted,
    bool backgroundDrawn) {
    if (!desktop.performanceOverlayVisible() || !backgroundDrawn) {
        return encodeStarted;
    }
    const auto overlayAndSubmitStarted = std::chrono::steady_clock::now();
    const double backgroundMilliseconds =
        std::chrono::duration<double, std::milli>(overlayAndSubmitStarted - encodeStarted).count();
    const double cpuWorkMilliseconds =
        prepareMilliseconds + backgroundMilliseconds + desktop.lastPerformanceOverlaySubmissionTailMilliseconds();
    const bool inThreeDimensionalSurface = scene != nullptr && scene->prepared != nullptr &&
                                           scene->prepared->surface.active && !scene->prepared->surface.mapOverlayOpen;
    const render::world::PlanetSurfaceRendererTelemetry rawTelemetry =
        scene != nullptr ? scene->surfaceRenderer.telemetry() : render::world::PlanetSurfaceRendererTelemetry{};
    const render::world::PlanetSurfaceRendererTelemetry frameTelemetry =
        inThreeDimensionalSurface ? rawTelemetry
                                  : render::world::PlanetSurfaceRendererTelemetry{
                                        .brickPoolUsedCount = 0U,
                                        .brickPoolCapacityCount = rawTelemetry.brickPoolCapacityCount,
                                        .activeMeshletCount = 0U,
                                        .activeSurfelBrickCount = 0U,
                                        .activeSurfelCount = 0U,
                                        .lastGpuEncodeMilliseconds = backgroundMilliseconds,
                                    };
    const double gpuEncodeMilliseconds =
        inThreeDimensionalSurface ? frameTelemetry.lastGpuEncodeMilliseconds : backgroundMilliseconds;
    desktop.setFrameProfilerSnapshot(engine::frameProfiler::latestFrameProfilerSnapshot());
    desktop.recordPerformanceOverlayFrame(scene != nullptr ? scene->prepared.get() : nullptr, frameTelemetry,
                                          renderWidthPixels, renderHeightPixels, cpuWorkMilliseconds,
                                          gpuEncodeMilliseconds, overlayAndSubmitStarted);
    return overlayAndSubmitStarted;
}

inline void recordDesktopPerformanceAfterSubmission(ui::DiagnosticHud& desktop,
                                                    std::chrono::steady_clock::time_point overlayAndSubmitStarted,
                                                    bool frameAccepted) {
    if (!desktop.performanceOverlayVisible() || !frameAccepted) {
        return;
    }
    const auto submittedClock = std::chrono::steady_clock::now();
    const double overlayAndSubmitMilliseconds =
        std::chrono::duration<double, std::milli>(submittedClock - overlayAndSubmitStarted).count();
    desktop.recordPerformanceOverlaySubmissionTail(overlayAndSubmitMilliseconds, submittedClock);
}

} // namespace derivean::application::detail
