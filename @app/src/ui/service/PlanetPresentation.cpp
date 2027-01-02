// Cohesive desktop planet-presentation sync unit (418 lines): updates 3D surface status bar (10 Hz throttled for
// continuous flight telemetry with immediate flush on mode/action changes), timeline, landing controls, inspector, and
// visibility/overlay synchronization from immutable PlanetFrame snapshots with cached RmlUi handles and direct
// ElementText updates.
#include "geography/fn/GeographicCoordinates.hpp"
#include "interface-backend/fn/SurfaceInspectorOverlayUi.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "planet/fn/SurfaceDayTimeJumpPresets.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "ui/constant/NoticeTimings.hpp"
#include "ui/planet/fn/BolideMapOverlay.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/planet/fn/PlanetaryClockHud.hpp"
#include "ui/planet/fn/SurfaceLandingControls.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <iterator>
#include <string>

namespace derivean::application::ui {
namespace {

constexpr std::uint64_t surfaceStatusTelemetryRefreshIntervalNanoseconds = 100'000'000ULL;

void appendFormattedDistance(std::string& destination, double meters) {
    if (std::abs(meters) >= 1000.0) {
        std::format_to(std::back_inserter(destination), "{:.2f} km", meters * 1.0e-3);
        return;
    }
    std::format_to(std::back_inserter(destination), "{:.1f} m", meters);
}

void ensureSurfaceStatusElementsResolved(Rml::ElementDocument& document, HudSurfaceStatusCacheState& cache) {
    if (cache.elementsResolved) {
        return;
    }
    cache.localTerrainStatusElement = &element(document, "localTerrainStatus");
    cache.bolideCountdownPillElement = &element(document, "bolideCountdownPill");
    cache.planetaryClockBarElement = &element(document, "planetaryClockBar");
    cache.planetaryClockPillElement = &element(document, "planetaryClockPill");
    cache.legendElement = &element(document, "legend");
    for (std::size_t index = 0U; index < engine::liveSurfaceTime::dayNightTimeScaleDescriptors.size(); ++index) {
        const auto& descriptor = engine::liveSurfaceTime::dayNightTimeScaleDescriptors[index];
        cache.surfaceTimeScaleButtons[index] =
            &element(document, std::format("surfaceTimeScale_{}", descriptor.identifier));
    }
    cache.formattedTerrainStatusBuffer.reserve(256U);
    cache.lastTerrainStatusText.reserve(256U);
    cache.formattedClockPillBuffer.reserve(64U);
    cache.lastClockPillText.reserve(64U);
    cache.elementsResolved = true;
}

void updateCachedVisibility(Rml::Element& target, bool visible, bool& hasCachedVisibility, bool& cachedVisibility) {
    if (hasCachedVisibility && cachedVisibility == visible) {
        return;
    }
    showElement(target, visible);
    cachedVisibility = visible;
    hasCachedVisibility = true;
}

} // namespace

void DiagnosticHud::updateSurfaceStatus(const PlanetFrame& frame) {
    auto& document = *document_;
    ensureSurfaceStatusElementsResolved(document, surfaceStatusCache_);
    auto& cache = surfaceStatusCache_;
    if (!frame.surface.active || frame.surface.mapOverlayOpen || !frame.status.snapshot) {
        labelCachedElement(*cache.localTerrainStatusElement, "", cache.lastTerrainStatusText,
                           cache.hasCachedTerrainStatusText);
        updateCachedVisibility(*cache.bolideCountdownPillElement, false, cache.hasCachedBolideVisible,
                               cache.cachedBolideVisible);
        labelCachedElement(*cache.bolideCountdownPillElement, "", cache.lastBolideSummaryText,
                           cache.hasCachedBolideSummaryText);
        cache.hasCachedTerrainStatusDiscreteKey = false;
        cache.lastTerrainStatusRefreshNanoseconds = 0U;
        cache.lastBolideStatusRefreshNanoseconds = 0U;
        return;
    }

    const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
    if (frame.surface.activeInboundBolide.has_value() && !panelVisibility_.setupVisible) {
        const bool bolideBecameVisible = !cache.hasCachedBolideVisible || !cache.cachedBolideVisible;
        const bool bolideRefreshElapsed = cache.lastBolideStatusRefreshNanoseconds == 0U ||
                                          (nowNanoseconds >= cache.lastBolideStatusRefreshNanoseconds &&
                                           (nowNanoseconds - cache.lastBolideStatusRefreshNanoseconds) >=
                                               surfaceStatusTelemetryRefreshIntervalNanoseconds);
        if (bolideBecameVisible || !cache.hasCachedBolideSummaryText || bolideRefreshElapsed) {
            const std::string bolideSummary = formatInboundBolideHudSummary(*frame.surface.activeInboundBolide);
            labelCachedElement(*cache.bolideCountdownPillElement, bolideSummary, cache.lastBolideSummaryText,
                               cache.hasCachedBolideSummaryText);
            cache.lastBolideStatusRefreshNanoseconds = nowNanoseconds;
        }
        updateCachedVisibility(*cache.bolideCountdownPillElement, true, cache.hasCachedBolideVisible,
                               cache.cachedBolideVisible);
    } else {
        updateCachedVisibility(*cache.bolideCountdownPillElement, false, cache.hasCachedBolideVisible,
                               cache.cachedBolideVisible);
        labelCachedElement(*cache.bolideCountdownPillElement, "", cache.lastBolideSummaryText,
                           cache.hasCachedBolideSummaryText);
        cache.lastBolideStatusRefreshNanoseconds = 0U;
    }

    if (!cache.hasCachedTimeScalePreset || cache.cachedTimeScalePreset != frame.surface.dayNightTimeScalePreset) {
        for (std::size_t index = 0U; index < engine::liveSurfaceTime::dayNightTimeScaleDescriptors.size(); ++index) {
            const auto& descriptor = engine::liveSurfaceTime::dayNightTimeScaleDescriptors[index];
            cache.surfaceTimeScaleButtons[index]->SetClass("chosen",
                                                           frame.surface.dayNightTimeScalePreset == descriptor.preset);
        }
        cache.cachedTimeScalePreset = frame.surface.dayNightTimeScalePreset;
        cache.hasCachedTimeScalePreset = true;
    }

    const auto& explorer = frame.surface.explorer;
    const bool flying = explorer.flying;
    const int cruiseMetersPerSecondRounded = static_cast<int>(std::lround(frame.surface.cruiseMetersPerSecond));
    const bool hasWater = frame.surface.surfaceWaterDepthMeters >= 0.05;
    const bool hasSeaIce = hasWater && frame.surface.surfaceSeaIceFraction >= 0.005;
    const bool discreteStateChanged =
        !cache.hasCachedTerrainStatusDiscreteKey || !cache.hasCachedTerrainStatusText ||
        cache.cachedStatusRunIdentity != frame.status.runIdentity ||
        cache.cachedStatusLandingGeneration != frame.surface.surfaceLandingGeneration ||
        cache.cachedStatusReliefPointer != frame.surface.relief.get() ||
        cache.cachedStatusExplorerUpUnit != explorer.up ||
        cache.cachedStatusLiveTimePlaying != frame.surface.liveTimePlaying ||
        cache.cachedStatusTimeScalePreset != frame.surface.dayNightTimeScalePreset ||
        cache.cachedStatusDayTimeJumpPresetIndex != frame.surface.dayTimeJumpPresetIndex ||
        cache.cachedStatusFlying != flying ||
        cache.cachedStatusCruiseMetersPerSecondRounded != cruiseMetersPerSecondRounded ||
        cache.cachedStatusFlashlightMode != frame.surface.flashlightMode ||
        cache.cachedStatusClayGeometryMode != frame.clayGeometryMode || cache.cachedStatusHasWater != hasWater ||
        cache.cachedStatusHasSeaIce != hasSeaIce;
    const bool telemetryRefreshElapsed = cache.lastTerrainStatusRefreshNanoseconds == 0U ||
                                         (nowNanoseconds >= cache.lastTerrainStatusRefreshNanoseconds &&
                                          (nowNanoseconds - cache.lastTerrainStatusRefreshNanoseconds) >=
                                              surfaceStatusTelemetryRefreshIntervalNanoseconds);
    if (!discreteStateChanged && !telemetryRefreshElapsed) {
        return;
    }

    cache.hasCachedTerrainStatusDiscreteKey = true;
    cache.lastTerrainStatusRefreshNanoseconds = nowNanoseconds;
    cache.cachedStatusRunIdentity = frame.status.runIdentity;
    cache.cachedStatusLandingGeneration = frame.surface.surfaceLandingGeneration;
    cache.cachedStatusReliefPointer = frame.surface.relief.get();
    cache.cachedStatusExplorerUpUnit = explorer.up;
    cache.cachedStatusLiveTimePlaying = frame.surface.liveTimePlaying;
    cache.cachedStatusTimeScalePreset = frame.surface.dayNightTimeScalePreset;
    cache.cachedStatusDayTimeJumpPresetIndex = frame.surface.dayTimeJumpPresetIndex;
    cache.cachedStatusFlying = flying;
    cache.cachedStatusCruiseMetersPerSecondRounded = cruiseMetersPerSecondRounded;
    cache.cachedStatusFlashlightMode = frame.surface.flashlightMode;
    cache.cachedStatusClayGeometryMode = frame.clayGeometryMode;
    cache.cachedStatusHasWater = hasWater;
    cache.cachedStatusHasSeaIce = hasSeaIce;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters);
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
    const double feetElevationMeters = engine::surfaceExplorer::hasActiveAbsoluteFlightElevation(explorer)
                                           ? explorer.absoluteFlightElevationMeters
                                           : (frame.surface.groundElevationMeters + explorer.altitudeMeters);
    const double radialDistanceFromCenterMeters = std::max(0.0, radiusMeters + feetElevationMeters);
    const std::size_t activeTileCount =
        planet_ != nullptr ? planet_->surfaceVisibleChunkCount() : frame.surface.activeTerrainTileCount;
    const std::string_view speedShortLabel =
        engine::liveSurfaceTime::dayNightTimeScaleShortLabel(frame.surface.dayNightTimeScalePreset);

    std::string& statusBuffer = cache.formattedTerrainStatusBuffer;
    statusBuffer.clear();
    if (frame.surface.liveTimePlaying) {
        if (frame.surface.localElapsedSeconds >= 0.5) {
            std::format_to(std::back_inserter(statusBuffer), "LIVE {} +{:.0f}s", speedShortLabel,
                           frame.surface.localElapsedSeconds);
        } else {
            std::format_to(std::back_inserter(statusBuffer), "LIVE {}", speedShortLabel);
        }
    } else {
        statusBuffer.append("PAUSED");
    }
    std::format_to(std::back_inserter(statusBuffer), " · T +{}  |  {}  |  Alt ",
                   surfaceDayTimeJumpLabel(frame.surface.dayTimeJumpPresetIndex), flying ? "FLY" : "WALK");
    appendFormattedDistance(statusBuffer, explorer.altitudeMeters);
    std::format_to(std::back_inserter(statusBuffer), " · R {:.3f} km  |  {} m/s  |  {:.2f}°{} {:.2f}°{}  |  ",
                   radialDistanceFromCenterMeters * 1.0e-3,
                   static_cast<int>(std::lround(frame.surface.cruiseMetersPerSecond)),
                   std::abs(geographic.latitudeDegrees), geographic.latitudeDegrees >= 0.0 ? "N" : "S",
                   std::abs(geographic.longitudeDegrees), geographic.longitudeDegrees >= 0.0 ? "E" : "W");

    if (frame.surface.relief != nullptr &&
        (frame.surface.surfaceSkinTemperatureKelvin > 0.0 || (frame.selection && frame.selection->occupied))) {
        const double displayedSkinTemperatureKelvin = frame.surface.surfaceSkinTemperatureKelvin > 0.0
                                                          ? frame.surface.surfaceSkinTemperatureKelvin
                                                          : frame.selection->temperatureKelvin;
        const double displayedIronMassFraction = frame.surface.hasSurfaceIronMassFraction
                                                     ? frame.surface.surfaceIronMassFraction
                                                     : (frame.selection ? frame.selection->ironMassFraction : 0.0);
        std::format_to(std::back_inserter(statusBuffer), "{:.0f} K · {:.0f}% Fe · {:.0f}% melt",
                       displayedSkinTemperatureKelvin, displayedIronMassFraction * 100.0,
                       frame.surface.surfaceLiquidMassFraction * 100.0);
    } else if (frame.selection && frame.selection->occupied) {
        const double displayedSkinTemperatureKelvin = frame.surface.surfaceSkinTemperatureKelvin > 0.0
                                                          ? frame.surface.surfaceSkinTemperatureKelvin
                                                          : frame.selection->temperatureKelvin;
        std::format_to(std::back_inserter(statusBuffer), "{:.0f} K · {:.0f}% Fe · {:.0f}% melt",
                       displayedSkinTemperatureKelvin, frame.selection->ironMassFraction * 100.0,
                       frame.selection->liquidMassFraction * 100.0);
    } else {
        statusBuffer.append("Vacuum");
    }
    if (frame.surface.surfaceWaterDepthMeters >= 0.05) {
        statusBuffer.append(" · ");
        appendFormattedDistance(statusBuffer, frame.surface.surfaceWaterDepthMeters);
        statusBuffer.append(" water");
        if (frame.surface.surfaceSeaIceFraction >= 0.005) {
            std::format_to(std::back_inserter(statusBuffer), " · {:.0f}% ice",
                           frame.surface.surfaceSeaIceFraction * 100.0);
        }
    }

    statusBuffer.append(" · ");
    if (const auto* columns = frame.status.snapshot->columns(); columns != nullptr &&
                                                                columns->parameters.enableAtmosphere &&
                                                                columns->atmosphere.surfacePressurePascals > 0.0) {
        const double scaleHeightMeters = std::max(columns->atmosphere.scaleHeightMeters, 1000.0);
        const double exponent = std::clamp(-feetElevationMeters / scaleHeightMeters, -40.0, 20.0);
        const double pressurePascals = columns->atmosphere.surfacePressurePascals * std::exp(exponent);
        if (pressurePascals >= 1.0e4) {
            std::format_to(std::back_inserter(statusBuffer), "{:.2f} bar", pressurePascals * 1.0e-5);
        } else if (pressurePascals >= 100.0) {
            std::format_to(std::back_inserter(statusBuffer), "{:.1f} kPa", pressurePascals * 1.0e-3);
        } else {
            std::format_to(std::back_inserter(statusBuffer), "{:.1f} Pa", pressurePascals);
        }
    } else {
        statusBuffer.append("Vacuum");
    }

    if (frame.surface.flashlightMode != render::world::SurfaceFlashlightMode::Off) {
        std::format_to(std::back_inserter(statusBuffer), "  |  Light: {}",
                       render::world::surfaceFlashlightModeLabel(frame.surface.flashlightMode));
    }
    if (frame.clayGeometryMode) {
        statusBuffer.append("  |  CLAY");
    }
    std::format_to(std::back_inserter(statusBuffer), "  |  {} tiles  |  [I] Inspect", activeTileCount);

    labelCachedElement(*cache.localTerrainStatusElement, statusBuffer, cache.lastTerrainStatusText,
                       cache.hasCachedTerrainStatusText);
}

void DiagnosticHud::updatePlanet(const PlanetFrame& frame) {
    const auto& status = frame.status;
    auto& visibility = panelVisibility_;
    const bool runChanged = visibility.displayedRun != status.runIdentity;
    if (runChanged) {
        visibility.displayedRun = status.runIdentity;
        visibility.displayedTarget.reset();
        performanceOverlay_.needsImmediateDomRefresh = true;
        performanceOverlay_.archetypeDelaunayTriangleHint = 0U;
        deepTimeProgressEstimate_ = {};
        element(*document_, "details").SetScrollTop(0);
        noticeBanner_.feedback.clear();
        noticeBanner_.feedbackDeadlineNanoseconds.reset();
        noticeBanner_.calculationError.clear();
        noticeBanner_.calculationErrorDismissed = false;
        noticeBanner_.calculationErrorDeadlineNanoseconds.reset();
        updateFeedback();
        if (visibility.interactive) {
            openForm(*document_, status.configuration, visibility.displayedRun != 0U);
        }
        visibility.homeMenuVisible = false;
        closeAllMapOverlays();
        mapOverlay_.pointOfInterestFilter.enabledCategories.fill(false);
        mapOverlay_.enabledArchetypes.fill(true);
        mapOverlay_.archetypePinsVisible = false;
        mapOverlay_.archetypePinsMutedInPanel = false;
        visibility.atlasLabelsVisible = false;
        mapOverlay_.bolideMarkersVisible = false;
        if (planet_ != nullptr) {
            planet_->retireOffMainThread(std::move(mapOverlay_.lastPointOfInterestCatalog));
            planet_->retireOffMainThread(std::move(mapOverlay_.lastArchetypeCatalog));
        } else {
            mapOverlay_.lastPointOfInterestCatalog.reset();
            mapOverlay_.lastArchetypeCatalog.reset();
        }
        ++mapOverlay_.catalogGeneration;
        ++mapOverlay_.archetypeCatalogGeneration;
        mapOverlay_.lastUpcomingBolide.reset();
        showSetup(false);
    }
    const bool available = status.snapshot != nullptr;
    const bool requested = planet_ && visibility.helpVisible ? planet_->inspectorVisible() : frame.inspectorVisible;
    const bool surfaceChanged = visibility.surfaceModeActive != frame.surface.active ||
                                visibility.surfaceMapOverlayOpen != frame.surface.mapOverlayOpen;
    const bool surfaceInspectorChanged = visibility.surfaceInspectorVisible != frame.surface.surfaceInspectorVisible;
    const bool performanceOverlayChanged = visibility.performanceOverlayVisible != frame.performanceOverlayVisible;
    const bool clayGeometryModeChanged = visibility.clayGeometryMode != frame.clayGeometryMode;
    if (visibility.inspectorVisible != requested || visibility.globeAvailable != available || surfaceChanged ||
        surfaceInspectorChanged || performanceOverlayChanged || clayGeometryModeChanged || runChanged || !available) {
        if (surfaceChanged) {
            cancelPointerInteractions(true);
            if (frame.surface.active && !frame.surface.mapOverlayOpen) {
                closeAllMapOverlays();
            }
            performanceOverlay_.needsImmediateDomRefresh = true;
        }
        if (performanceOverlayChanged) {
            applyPerformanceOverlayVisibility(frame.performanceOverlayVisible, false);
        }
        if (clayGeometryModeChanged) {
            applyClayGeometryMode(frame.clayGeometryMode, false);
        }
        visibility.inspectorVisible = requested;
        visibility.surfaceInspectorVisible = frame.surface.surfaceInspectorVisible;
        visibility.globeAvailable = available;
        visibility.surfaceModeActive = frame.surface.active;
        visibility.surfaceMapOverlayOpen = frame.surface.mapOverlayOpen;
        updateLayout();
    }
    if (visibility.interactive) {
        refreshResolutionModeControls();
        refreshFramePacingControls();
        if (runChanged || surfaceChanged || visibility.homeMenuVisible || visibility.setupVisible ||
            !archiveBrowser_.archiveAvailabilityLoaded ||
            (planet_ != nullptr && planet_->storageGeneration() != archiveBrowser_.lastObservedStorageGeneration)) {
            updateStorageButtons(false);
        }
        if (runChanged && !noticeBanner_.storageNoticeDeadlineNanoseconds.has_value()) {
            clearStorageNotice();
        }
    }
    if (visibility.displayedRun == 0U) {
        return;
    }

    auto& document = *document_;
    ensureSurfaceStatusElementsResolved(document, surfaceStatusCache_);
    auto& cache = surfaceStatusCache_;
    if (status.error != noticeBanner_.calculationError) {
        noticeBanner_.calculationError = status.error;
        noticeBanner_.calculationErrorDismissed = false;
        if (!noticeBanner_.calculationError.empty()) {
            noticeBanner_.calculationErrorDeadlineNanoseconds = SDL_GetTicksNS() + errorNoticeDurationNanoseconds;
        } else {
            noticeBanner_.calculationErrorDeadlineNanoseconds.reset();
        }
        updateFeedback();
    }

    const bool inThreeDimensionalSurface = frame.surface.active && !frame.surface.mapOverlayOpen;
    if (!inThreeDimensionalSurface || !available) {
        label(document, "inspectorSeed", std::format("Seed {}", status.configuration.seed));

        if (visibility.displayedTarget != status.targetStep) {
            field(document, "destination").SetValue(std::to_string(status.targetStep));
            visibility.displayedTarget = status.targetStep;
        }
        const double monotonicNowSeconds = static_cast<double>(SDL_GetTicksNS()) * 1.0e-9;
        displayTimeline(document, frame, visibility.interactive, deepTimeProgressEstimate_, monotonicNowSeconds);
        displaySurfaceLandingControls(document, frame);
    }
    if (!available) {
        updateCachedVisibility(*cache.planetaryClockBarElement, false, cache.hasCachedClockBarVisible,
                               cache.cachedClockBarVisible);
        labelCachedElement(*cache.planetaryClockPillElement, "", cache.lastClockPillText, cache.hasCachedClockPillText);
        label(document, "status", phaseLabel(status));
        label(document, "reason", "Building Voronoi planet…");
        return;
    }

    const bool clockVisible = inThreeDimensionalSurface && !visibility.setupVisible;
    if (inThreeDimensionalSurface) {
        formatPlanetaryClockPillLabelIntoBuffer(
            frame, cache.formattedClockPillBuffer, &cache.hasCachedPlanetaryClockAge,
            &cache.cachedPlanetaryClockWholeYears, &cache.cachedPlanetaryClockAgeLabel);
        labelCachedElement(*cache.planetaryClockPillElement, cache.formattedClockPillBuffer, cache.lastClockPillText,
                           cache.hasCachedClockPillText);
        updateCachedVisibility(*cache.planetaryClockBarElement, clockVisible, cache.hasCachedClockBarVisible,
                               cache.cachedClockBarVisible);
    } else {
        updateCachedVisibility(*cache.planetaryClockBarElement, false, cache.hasCachedClockBarVisible,
                               cache.cachedClockBarVisible);
        labelCachedElement(*cache.planetaryClockPillElement, "", cache.lastClockPillText, cache.hasCachedClockPillText);
    }
    updateSurfaceStatus(frame);
    if (inThreeDimensionalSurface) {
        updateCachedVisibility(*cache.legendElement, false, cache.hasCachedLegendVisible, cache.cachedLegendVisible);
    } else {
        cache.hasCachedLegendVisible = false;
        displayScale(document, frame);
        updateMapOverlays(frame);
    }
    const double stageWidthLogical =
        static_cast<double>(frame.viewport.w) / std::max(static_cast<double>(frame.pixelDensity), 1.0e-3);
    const double stageHeightLogical =
        static_cast<double>(frame.viewport.h) / std::max(static_cast<double>(frame.pixelDensity), 1.0e-3);
    render::interfaceBackend::updateSurfaceInspectorOverlayDocument(
        document, frame.surface.surfaceInspectionReport.get(),
        inThreeDimensionalSurface && !visibility.setupVisible && frame.surface.surfaceInspectorVisible,
        frame.surface.surfaceInspectionReportRevision, surfaceInspectorOverlayCache_, frame.surface.explorer,
        status.snapshot->reference.meanSurfaceRadiusMeters, frame.surface.relief.get(), stageWidthLogical,
        stageHeightLogical, frame.aspectRatio);
    if (visibility.inspectorVisible && !inThreeDimensionalSurface) {
        displayInspector(document, frame, visibility.interactive);
    }
}

} // namespace derivean::application::ui
