#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-inspection/fn/BuildSurfacePointInspectionReport.hpp"
#include "surface-inspection/schema/SurfacePointInspectionQuery.hpp"

#include <cmath>
#include <memory>
#include <utility>

namespace derivean::application {
namespace {

[[nodiscard]] std::expected<engine::surfaceInspection::SurfacePointInspectionQuery, std::string>
buildBaseSurfaceInspectionQuery(const PlanetControl& planet, const PlanetSurfaceSessionState& surfaceSession,
                                double viewportAspectRatio, double maximumDistanceMeters) {
    const auto status = planet.read();
    if (!status.snapshot) {
        return std::unexpected("There is no committed planet snapshot.");
    }
    if (!surfaceSession.surface.active || surfaceSession.surface.mapOverlayOpen) {
        return std::unexpected("Surface inspection requires active 3D surface mode. Call game_enter_surface first.");
    }
    if (!std::isfinite(maximumDistanceMeters) || !(maximumDistanceMeters > 0.0) ||
        maximumDistanceMeters > engine::surfaceInspection::absoluteSurfaceInspectionMaximumDistanceMeters) {
        return std::unexpected("maximumDistanceMeters must be finite and in (0, 250000].");
    }

    const double planetaryTimeSeconds =
        status.snapshot->sample ? status.snapshot->sample->time.elapsedSeconds.toDouble() : 0.0;

    engine::surfaceInspection::SurfacePointInspectionQuery query{};
    query.explorer = surfaceSession.surface.explorer;
    query.planetRadiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    query.viewportAspectRatio = viewportAspectRatio;
    query.verticalFieldOfViewRadians = engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians;
    query.maximumDistanceMeters = maximumDistanceMeters;
    query.planetaryTimeSeconds = planetaryTimeSeconds + surfaceSession.surface.localElapsedSeconds;
    if (surfaceSession.liveMesoSamplerProvider) {
        query.liveMesoSampler = surfaceSession.liveMesoSamplerProvider();
    }
    query.bandASignedDistanceField = surfaceSession.latestBandASignedDistanceField.get();
    query.thermalCycleContext =
        buildSurfaceThermalCycleContextForSnapshot(*status.snapshot, status.configuration.seed, surfaceSession.surface);
    return query;
}

[[nodiscard]] engine::surfaceInspection::SurfacePointInspectionReport evaluateAndApplyOverlayState(
    PlanetSurfaceSessionState& surfaceSession, const engine::surfaceInspection::SurfacePointInspectionQuery& query,
    std::optional<bool> showOverlay, bool& overlayStateChangedOut) {
    const auto report =
        engine::surfaceInspection::buildSurfacePointInspectionReport(query, surfaceSession.surface.relief.get());
    overlayStateChangedOut = showOverlay.has_value();
    if (showOverlay.has_value()) {
        if (*showOverlay) {
            surfaceSession.surface.surfaceInspectionReport =
                std::make_shared<const engine::surfaceInspection::SurfacePointInspectionReport>(report);
            surfaceSession.surface.surfaceInspectorVisible = true;
            ++surfaceSession.surface.surfaceInspectionReportRevision;
        } else {
            surfaceSession.surface.surfaceInspectorVisible = false;
            surfaceSession.surface.surfaceInspectionReport.reset();
            ++surfaceSession.surface.surfaceInspectionReportRevision;
        }
        ++surfaceSession.surfaceRevision;
    }
    return report;
}

} // namespace

void PlanetControl::setLiveMesoInspectionSamplerProvider(
    std::function<engine::surfaceInspection::LiveMesoInspectionSampler()> provider) noexcept {
    try {
        surfaceSession_.liveMesoSamplerProvider = provider;
        if (!surfaceSession_.liveMesoElevationChannel) {
            surfaceSession_.liveMesoElevationChannel =
                std::make_shared<engine::surfaceExplorer::LiveMesoElevationChannel>();
        }
        surfaceSession_.liveMesoElevationChannel->setSamplerProvider(std::move(provider));
        if (surfaceSession_.surface.relief &&
            surfaceSession_.surface.relief->liveMesoElevation != surfaceSession_.liveMesoElevationChannel) {
            auto updatedRelief =
                std::make_shared<engine::surfaceExplorer::SurfaceRelief>(*surfaceSession_.surface.relief);
            updatedRelief->liveMesoElevation = surfaceSession_.liveMesoElevationChannel;
            surfaceSession_.surface.relief = std::move(updatedRelief);
        }
    } catch (...) {
        if (surfaceSession_.liveMesoElevationChannel) {
            surfaceSession_.liveMesoElevationChannel->setSamplerProvider({});
        }
    }
}

std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string> PlanetControl::
    inspectSurfaceScreenPoint(double screenNormalizedX, double screenNormalizedY, double maximumDistanceMeters,
                              std::optional<bool> showOverlay) {
    if (!std::isfinite(screenNormalizedX) || !std::isfinite(screenNormalizedY) || screenNormalizedX < 0.0 ||
        screenNormalizedX > 1.0 || screenNormalizedY < 0.0 || screenNormalizedY > 1.0) {
        return std::unexpected("screenNormalizedX and screenNormalizedY must be in [0.0, 1.0].");
    }
    auto query =
        buildBaseSurfaceInspectionQuery(*this, surfaceSession_, currentViewportAspectRatio(), maximumDistanceMeters);
    if (!query) {
        return std::unexpected(std::move(query.error()));
    }
    query->targetKind = engine::surfaceInspection::SurfaceInspectionTargetKind::ScreenRay;
    query->screenNormalizedX = screenNormalizedX;
    query->screenNormalizedY = screenNormalizedY;

    bool overlayChanged = false;
    auto report = evaluateAndApplyOverlayState(surfaceSession_, *query, showOverlay, overlayChanged);
    if (overlayChanged) {
        invalidatePreparedFrame();
    }
    return report;
}

std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string> PlanetControl::
    inspectSurfaceGeographicPoint(double latitudeDegrees, double longitudeDegrees, double maximumDistanceMeters,
                                  std::optional<bool> showOverlay) {
    if (!std::isfinite(latitudeDegrees) || !std::isfinite(longitudeDegrees) || latitudeDegrees < -90.0 ||
        latitudeDegrees > 90.0) {
        return std::unexpected("latitudeDegrees must be in [-90, 90] and longitudeDegrees must be finite.");
    }
    auto query =
        buildBaseSurfaceInspectionQuery(*this, surfaceSession_, currentViewportAspectRatio(), maximumDistanceMeters);
    if (!query) {
        return std::unexpected(std::move(query.error()));
    }
    query->targetKind = engine::surfaceInspection::SurfaceInspectionTargetKind::GeographicPoint;
    query->latitudeDegrees = latitudeDegrees;
    query->longitudeDegrees = longitudeDegrees;

    bool overlayChanged = false;
    auto report = evaluateAndApplyOverlayState(surfaceSession_, *query, showOverlay, overlayChanged);
    if (overlayChanged) {
        invalidatePreparedFrame();
    }
    return report;
}

void PlanetControl::setSurfaceInspectorVisible(bool visible) {
    if (surfaceSession_.surface.surfaceInspectorVisible == visible &&
        (visible || !surfaceSession_.surface.surfaceInspectionReport)) {
        return;
    }
    surfaceSession_.surface.surfaceInspectorVisible = visible;
    if (!visible) {
        surfaceSession_.surface.surfaceInspectionReport.reset();
    }
    ++surfaceSession_.surface.surfaceInspectionReportRevision;
    ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
}

} // namespace derivean::application
