#include "planet/schema/PlanetFrame.hpp"
#include "planet/service/PlanetControl.hpp"
#include "resource/fn/ApplicationBuildMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "ui/diagnostics/constant/PerformanceOverlayConstants.hpp"
#include "ui/diagnostics/fn/EvaluatePerformanceMetrics.hpp"
#include "ui/diagnostics/fn/FormatPerformanceOverlay.hpp"
#include "ui/diagnostics/fn/ResolveCameraDominantArchetypeLabel.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_timer.h>
#include <chrono>
#include <cstdint>

namespace derivean::application::ui {

void DiagnosticHud::setPerformanceOverlayVisible(bool visible) {
    if (panelVisibility_.performanceOverlayVisible == visible) {
        return;
    }
    applyPerformanceOverlayVisibility(visible, true);
    if (document_ != nullptr) {
        updateLayout();
    }
}

void DiagnosticHud::togglePerformanceOverlay() {
    setPerformanceOverlayVisible(!panelVisibility_.performanceOverlayVisible);
}

void DiagnosticHud::setClayGeometryMode(bool enabled) {
    if (panelVisibility_.clayGeometryMode == enabled) {
        return;
    }
    applyClayGeometryMode(enabled, true);
}

void DiagnosticHud::toggleClayGeometryMode() {
    setClayGeometryMode(!panelVisibility_.clayGeometryMode);
}

void DiagnosticHud::applyClayGeometryMode(bool enabled, bool notifyPlanet) {
    panelVisibility_.clayGeometryMode = enabled;
    if (notifyPlanet && planet_ != nullptr) {
        planet_->setClayGeometryMode(enabled);
    }
    performanceOverlay_.needsImmediateDomRefresh = true;
    if (panelVisibility_.performanceOverlayVisible && document_ != nullptr) {
        const render::world::PlanetSurfaceRendererTelemetry fallbackTelemetry{
            .brickPoolCapacityCount = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity,
        };
        const PlanetFrame* presentedFrame = planet_ != nullptr ? planet_->presented() : nullptr;
        refreshPerformanceOverlayDom(presentedFrame, fallbackTelemetry, viewportWidthPixels_, viewportHeightPixels_,
                                     true);
    }
}

void DiagnosticHud::applyPerformanceOverlayVisibility(bool visible, bool notifyPlanet) {
    panelVisibility_.performanceOverlayVisible = visible;
    if (notifyPlanet && planet_ != nullptr) {
        planet_->setPerformanceOverlayVisible(visible);
    }
    performanceOverlay_.hasLastFrameSubmittedClock = false;
    performanceOverlay_.lastOverlayAndSubmitMilliseconds = 0.0;
    performanceOverlay_.needsImmediateDomRefresh = true;
    performanceOverlay_.lastDomRefreshNanoseconds = 0U;
    if (!visible) {
        resetPerformanceFrameRingBuffer(performanceOverlay_.ringBuffer);
        performanceOverlay_.displayedLines = {};
        if (document_ != nullptr) {
            show(*document_, "performanceOverlay", false);
        }
        return;
    }
    if (document_ != nullptr) {
        const render::world::PlanetSurfaceRendererTelemetry initialTelemetry{
            .brickPoolCapacityCount = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity,
        };
        const PlanetFrame* presentedFrame = planet_ != nullptr ? planet_->presented() : nullptr;
        refreshPerformanceOverlayDom(presentedFrame, initialTelemetry, viewportWidthPixels_, viewportHeightPixels_,
                                     true);
        show(*document_, "performanceOverlay", true);
    }
}

void DiagnosticHud::recordPerformanceOverlayFrame(const PlanetFrame* frame,
                                                  const render::world::PlanetSurfaceRendererTelemetry& surfaceTelemetry,
                                                  std::uint32_t renderWidthPixels, std::uint32_t renderHeightPixels,
                                                  double cpuWorkMilliseconds, double gpuEncodeMilliseconds,
                                                  std::chrono::steady_clock::time_point sampleClock) {
    if (!panelVisibility_.performanceOverlayVisible || document_ == nullptr) {
        return;
    }

    const double rawIntervalMilliseconds =
        performanceOverlay_.hasLastFrameSubmittedClock
            ? std::chrono::duration<double, std::milli>(sampleClock - performanceOverlay_.lastFrameSubmittedClock)
                  .count()
            : 0.0;
    const double effectiveFrameMilliseconds = resolveEffectiveFrameIntervalMilliseconds(
        rawIntervalMilliseconds, cpuWorkMilliseconds, performanceOverlay_.hasLastFrameSubmittedClock);
    recordPerformanceFrameSample(performanceOverlay_.ringBuffer,
                                 PerformanceFrameSample{
                                     .frameTimeMilliseconds = effectiveFrameMilliseconds,
                                     .cpuWorkMilliseconds = cpuWorkMilliseconds,
                                     .gpuEncodeMilliseconds = gpuEncodeMilliseconds,
                                 });

    refreshPerformanceOverlayDom(frame, surfaceTelemetry, renderWidthPixels, renderHeightPixels, false);
}

void DiagnosticHud::recordPerformanceOverlaySubmissionTail(
    double overlayAndSubmitMilliseconds, std::chrono::steady_clock::time_point submittedClock) noexcept {
    if (!panelVisibility_.performanceOverlayVisible) {
        return;
    }
    performanceOverlay_.lastOverlayAndSubmitMilliseconds =
        sanitizeNonNegativeMilliseconds(overlayAndSubmitMilliseconds);
    performanceOverlay_.lastFrameSubmittedClock = submittedClock;
    performanceOverlay_.hasLastFrameSubmittedClock = true;
}

void DiagnosticHud::refreshPerformanceOverlayDom(const PlanetFrame* frame,
                                                 const render::world::PlanetSurfaceRendererTelemetry& surfaceTelemetry,
                                                 std::uint32_t renderWidthPixels, std::uint32_t renderHeightPixels,
                                                 bool forceRefresh) {
    if (!panelVisibility_.performanceOverlayVisible || document_ == nullptr) {
        return;
    }

    const bool hasPlanet = (frame != nullptr && frame->status.runIdentity != 0U) || panelVisibility_.displayedRun != 0U;
    const bool surfaceModeActive =
        frame != nullptr ? (frame->surface.active && !frame->surface.mapOverlayOpen)
                         : (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen);
    const bool clayGeometryMode = panelVisibility_.clayGeometryMode;
    const std::uint64_t planetSeed = frame != nullptr ? frame->status.configuration.seed
                                                      : (planet_ != nullptr ? planet_->read().configuration.seed : 0U);
    const bool contextChanged = performanceOverlay_.lastContextSurfaceModeActive != surfaceModeActive ||
                                performanceOverlay_.lastContextHasPlanet != hasPlanet ||
                                performanceOverlay_.lastContextClayGeometryMode != clayGeometryMode ||
                                performanceOverlay_.lastContextPlanetSeed != planetSeed ||
                                performanceOverlay_.lastContextRenderWidthPixels != renderWidthPixels ||
                                performanceOverlay_.lastContextRenderHeightPixels != renderHeightPixels;

    const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
    const bool refreshIntervalElapsed = performanceOverlay_.lastDomRefreshNanoseconds == 0U ||
                                        (nowNanoseconds >= performanceOverlay_.lastDomRefreshNanoseconds &&
                                         (nowNanoseconds - performanceOverlay_.lastDomRefreshNanoseconds) >=
                                             performanceOverlayRefreshIntervalNanoseconds);
    if (!forceRefresh && !performanceOverlay_.needsImmediateDomRefresh && !contextChanged && !refreshIntervalElapsed) {
        return;
    }

    const PerformanceRollingSummary summary = evaluatePerformanceRollingSummary(performanceOverlay_.ringBuffer);
    performanceOverlay_.lastDomRefreshNanoseconds = nowNanoseconds;
    // Keep immediate refresh armed while showing pre-frame placeholders so the first rendered frame updates at once.
    performanceOverlay_.needsImmediateDomRefresh = (summary.sampleCount == 0U);
    performanceOverlay_.lastContextSurfaceModeActive = surfaceModeActive;
    performanceOverlay_.lastContextHasPlanet = hasPlanet;
    performanceOverlay_.lastContextClayGeometryMode = clayGeometryMode;
    performanceOverlay_.lastContextPlanetSeed = planetSeed;
    performanceOverlay_.lastContextRenderWidthPixels = renderWidthPixels;
    performanceOverlay_.lastContextRenderHeightPixels = renderHeightPixels;

    const std::string_view dominantArchetypeLabel =
        (surfaceModeActive && frame != nullptr)
            ? resolveCameraDominantArchetypeLabel(*frame, performanceOverlay_.archetypeDelaunayTriangleHint)
            : std::string_view{};
    const PerformanceOverlayContext context{
        .surfaceModeActive = surfaceModeActive,
        .hasPlanet = hasPlanet,
        .clayGeometryMode = clayGeometryMode,
        .planetSeed = planetSeed,
        .renderWidthPixels = renderWidthPixels,
        .renderHeightPixels = renderHeightPixels,
        .brickPoolUsedCount = surfaceTelemetry.brickPoolUsedCount,
        .brickPoolCapacityCount = surfaceTelemetry.brickPoolCapacityCount,
        .activeMeshletCount = surfaceTelemetry.activeMeshletCount,
        .activeSurfelCount = surfaceTelemetry.activeSurfelCount,
        .dominantArchetypeLabel = dominantArchetypeLabel,
        .buildCommitShortHash = applicationBuildCommitShortHash(),
    };

    const PerformanceOverlayLines nextLines = formatPerformanceOverlay(summary, context);
    if (nextLines.performanceLine != performanceOverlay_.displayedLines.performanceLine) {
        label(*document_, "performanceOverlayFrameLine", nextLines.performanceLine);
    }
    if (nextLines.rendererLine != performanceOverlay_.displayedLines.rendererLine) {
        label(*document_, "performanceOverlayRendererLine", nextLines.rendererLine);
    }
    if (nextLines.contextLine != performanceOverlay_.displayedLines.contextLine) {
        label(*document_, "performanceOverlayContextLine", nextLines.contextLine);
    }
    performanceOverlay_.displayedLines = nextLines;
}

} // namespace derivean::application::ui
