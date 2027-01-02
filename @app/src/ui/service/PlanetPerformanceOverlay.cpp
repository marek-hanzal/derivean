// Cohesive F3 performance overlay, TSR mode, frame-pacing, HDR display output, audio, and profiler HUD sync unit
// (328 lines).
#include "planet/schema/PlanetFrame.hpp"
#include "planet/service/PlanetControl.hpp"
#include "resource/fn/ApplicationBuildMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"
#include "ui/diagnostics/constant/PerformanceOverlayConstants.hpp"
#include "ui/diagnostics/fn/EvaluatePerformanceMetrics.hpp"
#include "ui/diagnostics/fn/FormatPerformanceOverlay.hpp"
#include "ui/diagnostics/fn/ResolveCameraDominantArchetypeLabel.hpp"
#include "ui/diagnostics/fn/SyncFramePacingControls.hpp"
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

void DiagnosticHud::refreshResolutionModeControls() {
    if (document_ == nullptr || planet_ == nullptr) {
        return;
    }
    const auto activeMode = planet_->temporalResolutionMode();
    const int fixedScalePercent = static_cast<int>(std::lround(planet_->temporalFixedRenderScale() * 100.0f));
    if (performanceOverlay_.hasCachedResolutionModeControls &&
        performanceOverlay_.cachedControlTemporalResolutionMode == activeMode &&
        performanceOverlay_.cachedControlFixedScalePercent == fixedScalePercent) {
        return;
    }
    performanceOverlay_.hasCachedResolutionModeControls = true;
    performanceOverlay_.cachedControlTemporalResolutionMode = activeMode;
    performanceOverlay_.cachedControlFixedScalePercent = fixedScalePercent;
    const auto markButton = [&](std::string_view identifier, bool chosen) {
        if (auto* buttonElement = document_->GetElementById(std::string{identifier}); buttonElement != nullptr) {
            buttonElement->SetClass("chosen", chosen);
        }
    };
    using render::temporalSuperResolution::TemporalResolutionMode;
    markButton("temporalMode_native", activeMode == TemporalResolutionMode::Native);
    markButton("temporalMode_fixed", activeMode == TemporalResolutionMode::FixedScale);
    markButton("temporalMode_auto60", activeMode == TemporalResolutionMode::Auto60FramesPerSecond);
    markButton("temporalMode_auto120", activeMode == TemporalResolutionMode::Auto120FramesPerSecond);
    markButton("temporalScale_60", fixedScalePercent <= 67);
    markButton("temporalScale_75", fixedScalePercent > 67 && fixedScalePercent <= 80);
    markButton("temporalScale_85", fixedScalePercent > 80 && fixedScalePercent <= 92);
    markButton("temporalScale_100", fixedScalePercent > 92);
    show(*document_, "pauseFixedScaleRow", activeMode == TemporalResolutionMode::FixedScale);
    performanceOverlay_.needsImmediateDomRefresh = true;
}

void DiagnosticHud::refreshFramePacingControls() {
    if (document_ == nullptr || planet_ == nullptr) {
        return;
    }
    const auto activePolicy = planet_->framePacingPolicy();
    const auto activeQuietSetting = planet_->quietLaptopModeSetting();
    const auto activeHdrPreference = planet_->highDynamicRangePreference();
    const bool activeAudioEnabled = planet_->audioEnabled();
    if (performanceOverlay_.hasCachedFramePacingControls &&
        performanceOverlay_.cachedControlFramePacingPolicy == activePolicy &&
        performanceOverlay_.cachedControlQuietLaptopModeSetting == activeQuietSetting &&
        performanceOverlay_.cachedControlHighDynamicRangePreference == activeHdrPreference &&
        performanceOverlay_.cachedControlAudioEnabled == activeAudioEnabled) {
        return;
    }
    performanceOverlay_.hasCachedFramePacingControls = true;
    performanceOverlay_.cachedControlFramePacingPolicy = activePolicy;
    performanceOverlay_.cachedControlQuietLaptopModeSetting = activeQuietSetting;
    performanceOverlay_.cachedControlHighDynamicRangePreference = activeHdrPreference;
    performanceOverlay_.cachedControlAudioEnabled = activeAudioEnabled;
    syncPauseMenuFramePacingButtons(*document_, activePolicy, activeQuietSetting, activeHdrPreference,
                                    activeAudioEnabled);
    performanceOverlay_.framePacingTelemetry.policy = activePolicy;
    performanceOverlay_.framePacingTelemetry.quietLaptopModeSetting = activeQuietSetting;
    performanceOverlay_.displayOutputTelemetry.preference = activeHdrPreference;
    performanceOverlay_.needsImmediateDomRefresh = true;
}

void DiagnosticHud::setFramePacingTelemetry(const DesktopFramePacingTelemetry& telemetry) noexcept {
    performanceOverlay_.framePacingTelemetry = telemetry;
}

void DiagnosticHud::setDisplayOutputTelemetry(const DesktopDisplayOutputTelemetry& telemetry) noexcept {
    performanceOverlay_.displayOutputTelemetry = telemetry;
}

void DiagnosticHud::setFrameProfilerSnapshot(const engine::frameProfiler::FrameProfilerSnapshot& snapshot) noexcept {
    performanceOverlay_.frameProfilerSnapshot = snapshot;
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
    const auto& temporalTelemetry = surfaceTelemetry.temporalSuperResolution;
    const std::uint32_t internalRenderWidthPixels = surfaceModeActive ? temporalTelemetry.internalWidthPixels : 0U;
    const std::uint32_t internalRenderHeightPixels = surfaceModeActive ? temporalTelemetry.internalHeightPixels : 0U;
    const auto temporalMode =
        surfaceModeActive ? temporalTelemetry.mode
                          : (planet_ != nullptr ? planet_->temporalResolutionMode()
                                                : render::temporalSuperResolution::TemporalResolutionMode::Native);
    DesktopFramePacingTelemetry pacingTelemetry = performanceOverlay_.framePacingTelemetry;
    DesktopDisplayOutputTelemetry displayOutputTelemetry = performanceOverlay_.displayOutputTelemetry;
    if (planet_ != nullptr) {
        pacingTelemetry.policy = planet_->framePacingPolicy();
        pacingTelemetry.quietLaptopModeSetting = planet_->quietLaptopModeSetting();
        displayOutputTelemetry.preference = planet_->highDynamicRangePreference();
    }
    const bool contextChanged =
        performanceOverlay_.lastContextSurfaceModeActive != surfaceModeActive ||
        performanceOverlay_.lastContextHasPlanet != hasPlanet ||
        performanceOverlay_.lastContextClayGeometryMode != clayGeometryMode ||
        performanceOverlay_.lastContextPlanetSeed != planetSeed ||
        performanceOverlay_.lastContextRenderWidthPixels != renderWidthPixels ||
        performanceOverlay_.lastContextRenderHeightPixels != renderHeightPixels ||
        performanceOverlay_.lastContextInternalRenderWidthPixels != internalRenderWidthPixels ||
        performanceOverlay_.lastContextInternalRenderHeightPixels != internalRenderHeightPixels ||
        performanceOverlay_.lastContextTemporalResolutionMode != temporalMode ||
        performanceOverlay_.lastContextFramePacingPolicy != pacingTelemetry.policy ||
        performanceOverlay_.lastContextQuietThrottleState != pacingTelemetry.throttleState ||
        performanceOverlay_.lastContextDetectedRefreshHertz != pacingTelemetry.detectedDisplayRefreshHertz ||
        performanceOverlay_.lastContextActiveTargetHertz != pacingTelemetry.activeTargetFrameRateHertz ||
        performanceOverlay_.lastContextQuietLaptopModeActive != pacingTelemetry.quietLaptopModeActive ||
        performanceOverlay_.lastContextDisplayOutputTelemetry != displayOutputTelemetry ||
        performanceOverlay_.lastContextProfilerHasSamples !=
            (performanceOverlay_.frameProfilerSnapshot.rollingFrameSampleCount > 0U);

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
    performanceOverlay_.lastContextInternalRenderWidthPixels = internalRenderWidthPixels;
    performanceOverlay_.lastContextInternalRenderHeightPixels = internalRenderHeightPixels;
    performanceOverlay_.lastContextTemporalResolutionMode = temporalMode;
    performanceOverlay_.lastContextFramePacingPolicy = pacingTelemetry.policy;
    performanceOverlay_.lastContextQuietThrottleState = pacingTelemetry.throttleState;
    performanceOverlay_.lastContextDetectedRefreshHertz = pacingTelemetry.detectedDisplayRefreshHertz;
    performanceOverlay_.lastContextActiveTargetHertz = pacingTelemetry.activeTargetFrameRateHertz;
    performanceOverlay_.lastContextQuietLaptopModeActive = pacingTelemetry.quietLaptopModeActive;
    performanceOverlay_.lastContextDisplayOutputTelemetry = displayOutputTelemetry;
    performanceOverlay_.lastContextProfilerHasSamples =
        (performanceOverlay_.frameProfilerSnapshot.rollingFrameSampleCount > 0U);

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
        .internalRenderWidthPixels = internalRenderWidthPixels,
        .internalRenderHeightPixels = internalRenderHeightPixels,
        .temporalRenderScale = temporalTelemetry.activeRenderScale,
        .temporalResolutionMode = temporalMode,
        .brickPoolUsedCount = surfaceTelemetry.brickPoolUsedCount,
        .brickPoolCapacityCount = surfaceTelemetry.brickPoolCapacityCount,
        .activeMeshletCount = surfaceTelemetry.activeMeshletCount,
        .activeSurfelCount = surfaceTelemetry.activeSurfelCount,
        .dominantArchetypeLabel = dominantArchetypeLabel,
        .buildCommitShortHash = applicationBuildCommitShortHash(),
        .framePacing = pacingTelemetry,
        .displayOutput = displayOutputTelemetry,
        .frameProfiler = performanceOverlay_.frameProfilerSnapshot,
    };

    const PerformanceOverlayLines nextLines = formatPerformanceOverlay(summary, context);
    if (nextLines.performanceLine != performanceOverlay_.displayedLines.performanceLine) {
        label(*document_, "performanceOverlayFrameLine", nextLines.performanceLine);
    }
    if (nextLines.rendererLine != performanceOverlay_.displayedLines.rendererLine) {
        label(*document_, "performanceOverlayRendererLine", nextLines.rendererLine);
    }
    if (nextLines.pacingLine != performanceOverlay_.displayedLines.pacingLine) {
        label(*document_, "performanceOverlayPacingLine", nextLines.pacingLine);
    }
    if (nextLines.profilerLine != performanceOverlay_.displayedLines.profilerLine) {
        label(*document_, "performanceOverlayProfilerLine", nextLines.profilerLine);
    }
    if (nextLines.zonesLine != performanceOverlay_.displayedLines.zonesLine || forceRefresh) {
        label(*document_, "performanceOverlayZonesLine", nextLines.zonesLine);
        show(*document_, "performanceOverlayZonesLine", !nextLines.zonesLine.empty());
    }
    if (nextLines.contextLine != performanceOverlay_.displayedLines.contextLine) {
        label(*document_, "performanceOverlayContextLine", nextLines.contextLine);
    }
    performanceOverlay_.displayedLines = nextLines;
}

} // namespace derivean::application::ui
