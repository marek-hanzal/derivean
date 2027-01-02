// Cohesive desktop planet-presentation sync unit (290 lines): updates 3D surface status bar, timeline, landing
// controls, inspector, and visibility/overlay synchronization from immutable PlanetFrame snapshots.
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
#include <string>

namespace derivean::application::ui {
namespace {

std::string formatDistance(double meters) {
    if (std::abs(meters) >= 1000.0) {
        return std::format("{:.2f} km", meters * 1.0e-3);
    }
    return std::format("{:.1f} m", meters);
}

std::string formatRadialDistanceKilometers(double meters) {
    return std::format("{:.3f} km", meters * 1.0e-3);
}

std::string formatLatitude(double degrees) {
    return std::format("{:.2f}°{}", std::abs(degrees), degrees >= 0.0 ? "N" : "S");
}

std::string formatLongitude(double degrees) {
    return std::format("{:.2f}°{}", std::abs(degrees), degrees >= 0.0 ? "E" : "W");
}

} // namespace

void DiagnosticHud::updateSurfaceStatus(const PlanetFrame& frame) {
    auto& document = *document_;
    if (!frame.surface.active || frame.surface.mapOverlayOpen || !frame.status.snapshot) {
        label(document, "localTerrainStatus", "");
        show(document, "bolideCountdownPill", false);
        label(document, "bolideCountdownPill", "");
        return;
    }

    if (frame.surface.activeInboundBolide.has_value() && !panelVisibility_.setupVisible) {
        label(document, "bolideCountdownPill", formatInboundBolideHudSummary(*frame.surface.activeInboundBolide));
        show(document, "bolideCountdownPill", true);
    } else {
        show(document, "bolideCountdownPill", false);
        label(document, "bolideCountdownPill", "");
    }

    const auto& explorer = frame.surface.explorer;
    const bool flying = explorer.flying;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters);
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});

    std::string materialSummary = "Vacuum";
    if (frame.surface.relief != nullptr &&
        (frame.surface.surfaceSkinTemperatureKelvin > 0.0 || (frame.selection && frame.selection->occupied))) {
        const double displayedSkinTemperatureKelvin = frame.surface.surfaceSkinTemperatureKelvin > 0.0
                                                          ? frame.surface.surfaceSkinTemperatureKelvin
                                                          : frame.selection->temperatureKelvin;
        const double displayedIronMassFraction = frame.surface.hasSurfaceIronMassFraction
                                                     ? frame.surface.surfaceIronMassFraction
                                                     : (frame.selection ? frame.selection->ironMassFraction : 0.0);
        materialSummary =
            std::format("{:.0f} K · {:.0f}% Fe · {:.0f}% melt", displayedSkinTemperatureKelvin,
                        displayedIronMassFraction * 100.0, frame.surface.surfaceLiquidMassFraction * 100.0);
    } else if (frame.selection && frame.selection->occupied) {
        const double displayedSkinTemperatureKelvin = frame.surface.surfaceSkinTemperatureKelvin > 0.0
                                                          ? frame.surface.surfaceSkinTemperatureKelvin
                                                          : frame.selection->temperatureKelvin;
        materialSummary =
            std::format("{:.0f} K · {:.0f}% Fe · {:.0f}% melt", displayedSkinTemperatureKelvin,
                        frame.selection->ironMassFraction * 100.0, frame.selection->liquidMassFraction * 100.0);
    }
    if (frame.surface.surfaceWaterDepthMeters >= 0.05) {
        materialSummary += std::format(" · {} water", formatDistance(frame.surface.surfaceWaterDepthMeters));
        if (frame.surface.surfaceSeaIceFraction >= 0.005) {
            materialSummary += std::format(" · {:.0f}% ice", frame.surface.surfaceSeaIceFraction * 100.0);
        }
    }
    const std::string flashlightSegment =
        frame.surface.flashlightMode == render::world::SurfaceFlashlightMode::Off
            ? std::string{}
            : std::format("  |  Light: {}", render::world::surfaceFlashlightModeLabel(frame.surface.flashlightMode));
    const std::string clayGeometrySegment = frame.clayGeometryMode ? std::string{"  |  CLAY"} : std::string{};
    const std::size_t activeTileCount =
        planet_ != nullptr ? planet_->surfaceVisibleChunkCount() : frame.surface.activeTerrainTileCount;
    const std::string chunkText = std::format("{} tiles", activeTileCount);
    const std::string_view speedShortLabel =
        engine::liveSurfaceTime::dayNightTimeScaleShortLabel(frame.surface.dayNightTimeScalePreset);
    const std::string liveClockText =
        frame.surface.liveTimePlaying
            ? (frame.surface.localElapsedSeconds >= 0.5
                   ? std::format("LIVE {} +{:.0f}s", speedShortLabel, frame.surface.localElapsedSeconds)
                   : std::format("LIVE {}", speedShortLabel))
            : std::string{"PAUSED"};
    const std::string liveSegment =
        std::format("{} · T +{}", liveClockText, surfaceDayTimeJumpLabel(frame.surface.dayTimeJumpPresetIndex));
    for (const auto& descriptor : engine::liveSurfaceTime::dayNightTimeScaleDescriptors) {
        const std::string buttonIdentifier = std::format("surfaceTimeScale_{}", descriptor.identifier);
        element(document, buttonIdentifier)
            .SetClass("chosen", frame.surface.dayNightTimeScalePreset == descriptor.preset);
    }

    const double feetElevationMeters = engine::surfaceExplorer::hasActiveAbsoluteFlightElevation(explorer)
                                           ? explorer.absoluteFlightElevationMeters
                                           : (frame.surface.groundElevationMeters + explorer.altitudeMeters);
    const double radialDistanceFromCenterMeters = std::max(0.0, radiusMeters + feetElevationMeters);

    std::string atmosphereSummary = "Vacuum";
    if (const auto* columns = frame.status.snapshot->columns(); columns != nullptr &&
                                                                columns->parameters.enableAtmosphere &&
                                                                columns->atmosphere.surfacePressurePascals > 0.0) {
        const double scaleHeightMeters = std::max(columns->atmosphere.scaleHeightMeters, 1000.0);
        const double exponent = std::clamp(-feetElevationMeters / scaleHeightMeters, -40.0, 20.0);
        const double pressurePascals = columns->atmosphere.surfacePressurePascals * std::exp(exponent);
        if (pressurePascals >= 1.0e4) {
            atmosphereSummary = std::format("{:.2f} bar", pressurePascals * 1.0e-5);
        } else if (pressurePascals >= 100.0) {
            atmosphereSummary = std::format("{:.1f} kPa", pressurePascals * 1.0e-3);
        } else {
            atmosphereSummary = std::format("{:.1f} Pa", pressurePascals);
        }
    }

    label(document, "localTerrainStatus",
          std::format("{}  |  {}  |  Alt {} · R {}  |  {} m/s  |  {} {}  |  {} · {}{}{}  |  {}  |  [I] Inspect",
                      liveSegment, flying ? "FLY" : "WALK", formatDistance(explorer.altitudeMeters),
                      formatRadialDistanceKilometers(radialDistanceFromCenterMeters),
                      static_cast<int>(std::lround(frame.surface.cruiseMetersPerSecond)),
                      formatLatitude(geographic.latitudeDegrees), formatLongitude(geographic.longitudeDegrees),
                      materialSummary, atmosphereSummary, flashlightSegment, clayGeometrySegment, chunkText));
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
        updatePlanetaryClockPill(document, frame, false);
        label(document, "status", phaseLabel(status));
        label(document, "reason", "Building Voronoi planet…");
        return;
    }

    updatePlanetaryClockPill(document, frame, inThreeDimensionalSurface && !visibility.setupVisible);
    updateSurfaceStatus(frame);
    if (inThreeDimensionalSurface) {
        show(document, "legend", false);
    } else {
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
