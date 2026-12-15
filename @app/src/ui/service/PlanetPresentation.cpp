#include "geography/fn/GeographicCoordinates.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "ui/constant/NoticeTimings.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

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

std::string formatLatitude(double degrees) {
    return std::format("{:.2f}°{}", std::abs(degrees), degrees >= 0.0 ? "N" : "S");
}

std::string formatLongitude(double degrees) {
    return std::format("{:.2f}°{}", std::abs(degrees), degrees >= 0.0 ? "E" : "W");
}

} // namespace

void DiagnosticHud::updateSurfaceStatus(const PlanetFrame& frame) {
    auto& document = *document_;
    if (!frame.surface.active || !frame.status.snapshot) {
        label(document, "localTerrainStatus", "");
        return;
    }
    if (frame.surface.flatMap) {
        label(document, "localTerrainStatus",
              "2:1 Surface Map   ·   Click to inspect   ·   Double-click to teleport   ·   Drag to pan   ·   Wheel "
              "to zoom   ·   Tab for 3D");
        return;
    }

    const auto& explorer = frame.surface.explorer;
    const bool flying = explorer.flying;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters);
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});

    std::string materialSummary = "Vacuum";
    if (frame.selection && frame.selection->occupied) {
        materialSummary =
            std::format("{:.0f} K · {:.0f}% Fe · {:.0f}% melt", frame.selection->temperatureKelvin,
                        frame.selection->ironMassFraction * 100.0, frame.selection->liquidMassFraction * 100.0);
    }
    const std::string flashlightSegment =
        frame.surface.flashlightMode == render::world::SurfaceFlashlightMode::Off
            ? std::string{}
            : std::format("  |  Light: {}", render::world::surfaceFlashlightModeLabel(frame.surface.flashlightMode));
    const std::size_t streamChunks = frame.surface.chunkStream.chunks.size();
    const std::string chunkText = std::format("{} chunks", streamChunks);

    label(document, "localTerrainStatus",
          std::format("{}  |  Alt {}  |  {} m/s  |  {} {}  |  {}{}  |  {}", flying ? "FLY" : "WALK",
                      formatDistance(explorer.altitudeMeters),
                      static_cast<int>(std::lround(frame.surface.cruiseMetersPerSecond)),
                      formatLatitude(geographic.latitudeDegrees), formatLongitude(geographic.longitudeDegrees),
                      materialSummary, flashlightSegment, chunkText));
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
        showSetup(false);
    }
    const bool available = status.snapshot != nullptr;
    const bool requested = planet_ && helpVisible_ ? planet_->inspectorVisible() : frame.inspectorVisible;
    const bool surfaceChanged = surfaceModeActive_ != frame.surface.active || surfaceFlatMap_ != frame.surface.flatMap;
    if (inspectorVisible_ != requested || globeAvailable_ != available || surfaceChanged || runChanged || !available) {
        if (surfaceChanged) {
            cancelPointerInteractions(true);
        }
        inspectorVisible_ = requested;
        globeAvailable_ = available;
        surfaceModeActive_ = frame.surface.active;
        surfaceFlatMap_ = frame.surface.flatMap;
        updateLayout();
    }
    updateStorage(frame, runChanged);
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

    if (available && status.snapshot->sample && status.snapshot->sample->matter &&
        status.snapshot->sample->matter->grid) {
        const auto& grid = *status.snapshot->sample->matter->grid;
        label(document, "identity",
              std::format("Seed {}   /   {} Voronoi cols · {} cells", status.configuration.seed, grid.totalCellCount,
                          world::cellCount(*status.snapshot->sample->matter->fields)));
    } else {
        label(document, "identity", std::format("Seed {}", status.configuration.seed));
    }

    if (displayedTarget_ != status.targetStep) {
        field(document, "destination").SetValue(std::to_string(status.targetStep));
        displayedTarget_ = status.targetStep;
    }
    displayTimeline(document, frame);
    if (!available) {
        label(document, "status", phaseLabel(status));
        label(document, "reason", "Building Voronoi planet…");
        return;
    }

    element(document, "daylight").SetClass("chosen", frame.view.daylight);
    const bool showingFlatMap = frame.surface.active ? frame.surface.flatMap : frame.view.flatMap;
    element(document, "flatMap").SetClass("chosen", showingFlatMap);
    label(document, "flatMap",
          frame.surface.active ? (frame.surface.flatMap ? "3D surface [Tab]" : "Flat map [Tab]")
                               : (frame.view.flatMap ? "Globe [Tab]" : "Flat map [Tab]"));
    element(document, "grid")
        .SetClass("chosen",
                  (frame.surface.active && !frame.surface.flatMap) ? frame.surface.showVoxelGrid : frame.view.showGrid);
    updateSurfaceStatus(frame);
    if (frame.surface.active && !frame.surface.flatMap) {
        show(document, "legend", false);
    } else {
        displayScale(document, frame);
    }
    if (inspectorVisible_) {
        displayInspector(document, frame, interactive_);
    }
}

} // namespace derivean::application::ui
