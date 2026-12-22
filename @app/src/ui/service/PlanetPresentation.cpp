#include "geography/fn/GeographicCoordinates.hpp"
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

    if (frame.surface.activeInboundBolide.has_value() && !setupVisible_) {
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
    if (frame.selection && frame.selection->occupied) {
        const double displayedSkinTemperatureKelvin = frame.surface.surfaceSkinTemperatureKelvin > 0.0
                                                          ? frame.surface.surfaceSkinTemperatureKelvin
                                                          : frame.selection->temperatureKelvin;
        materialSummary =
            std::format("{:.0f} K · {:.0f}% Fe · {:.0f}% melt", displayedSkinTemperatureKelvin,
                        frame.selection->ironMassFraction * 100.0, frame.selection->liquidMassFraction * 100.0);
    }
    const std::string flashlightSegment =
        frame.surface.flashlightMode == render::world::SurfaceFlashlightMode::Off
            ? std::string{}
            : std::format("  |  Light: {}", render::world::surfaceFlashlightModeLabel(frame.surface.flashlightMode));
    const std::size_t streamChunks = frame.surface.chunkStream.chunks.size();
    const std::string chunkText = std::format("{} chunks", streamChunks);
    const std::string liveClockText = frame.surface.liveTimePlaying
                                          ? (frame.surface.localElapsedSeconds >= 0.5
                                                 ? std::format("LIVE +{:.0f}s", frame.surface.localElapsedSeconds)
                                                 : std::string{"LIVE"})
                                          : std::string{"PAUSED"};
    const std::string liveSegment =
        std::format("{} · T +{}", liveClockText, surfaceDayTimeJumpLabel(frame.surface.dayTimeJumpPresetIndex));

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
          std::format("{}  |  {}  |  Alt {} · R {}  |  {} m/s  |  {} {}  |  {} · {}{}  |  {}", liveSegment,
                      flying ? "FLY" : "WALK", formatDistance(explorer.altitudeMeters),
                      formatRadialDistanceKilometers(radialDistanceFromCenterMeters),
                      static_cast<int>(std::lround(frame.surface.cruiseMetersPerSecond)),
                      formatLatitude(geographic.latitudeDegrees), formatLongitude(geographic.longitudeDegrees),
                      materialSummary, atmosphereSummary, flashlightSegment, chunkText));
}

void DiagnosticHud::updatePlanet(const PlanetFrame& frame) {
    const auto& status = frame.status;
    const bool runChanged = displayedRun_ != status.runIdentity;
    if (runChanged) {
        displayedRun_ = status.runIdentity;
        displayedTarget_.reset();
        field(*document_, "depth").SetValue("");
        updateDepthButtonState(*document_);
        element(*document_, "details").SetScrollTop(0);
        feedback_.clear();
        feedbackDeadlineNanoseconds_.reset();
        calculationError_.clear();
        calculationErrorDismissed_ = false;
        calculationErrorDeadlineNanoseconds_.reset();
        updateFeedback();
        if (interactive_) {
            openForm(*document_, status.configuration, displayedRun_ != 0U);
        }
        homeMenuVisible_ = false;
        closeAllMapOverlays();
        pointOfInterestFilter_.enabledCategories.fill(false);
        atlasLabelsVisible_ = false;
        bolideMarkersVisible_ = false;
        lastPointOfInterestCatalog_.reset();
        lastUpcomingBolide_.reset();
        showSetup(false);
    }
    const bool available = status.snapshot != nullptr;
    const bool requested = planet_ && helpVisible_ ? planet_->inspectorVisible() : frame.inspectorVisible;
    const bool surfaceChanged =
        surfaceModeActive_ != frame.surface.active || surfaceMapOverlayOpen_ != frame.surface.mapOverlayOpen;
    if (inspectorVisible_ != requested || globeAvailable_ != available || surfaceChanged || runChanged || !available) {
        if (surfaceChanged) {
            cancelPointerInteractions(true);
            if (frame.surface.active && !frame.surface.mapOverlayOpen) {
                closeAllMapOverlays();
            }
        }
        inspectorVisible_ = requested;
        globeAvailable_ = available;
        surfaceModeActive_ = frame.surface.active;
        surfaceMapOverlayOpen_ = frame.surface.mapOverlayOpen;
        updateLayout();
    }
    if (interactive_) {
        updateStorageButtons();
        if (runChanged) {
            clearStorageNotice();
        }
    }
    if (displayedRun_ == 0U) {
        return;
    }

    auto& document = *document_;
    if (status.error != calculationError_) {
        calculationError_ = status.error;
        calculationErrorDismissed_ = false;
        if (!calculationError_.empty()) {
            calculationErrorDeadlineNanoseconds_ = SDL_GetTicksNS() + errorNoticeDurationNanoseconds;
        } else {
            calculationErrorDeadlineNanoseconds_.reset();
        }
        updateFeedback();
    }

    label(document, "identity", std::format("·  Seed {}", status.configuration.seed));

    if (displayedTarget_ != status.targetStep) {
        field(document, "destination").SetValue(std::to_string(status.targetStep));
        displayedTarget_ = status.targetStep;
    }
    displayTimeline(document, frame, interactive_);
    if (!available) {
        label(document, "status", phaseLabel(status));
        label(document, "reason", "Building Voronoi planet…");
        return;
    }

    updateSurfaceStatus(frame);
    if (frame.surface.active && !frame.surface.mapOverlayOpen) {
        show(document, "legend", false);
    } else {
        displayScale(document, frame);
    }
    updateMapOverlays(frame);
    if (inspectorVisible_) {
        displayInspector(document, frame, interactive_);
    }
}

} // namespace derivean::application::ui
