#include "planet/service/PlanetControl.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::application {
namespace {

[[nodiscard]] PlanetControl::Result applyFocusedPlanetaryTarget(
    PlanetViewportState& viewport, PlanetPresentationState& presentation, const engine::planetRun::Status& status,
    const core::Vector3Double& targetDirection, double latitudeDegrees, double longitudeDegrees, bool flatMapActive,
    double aspectRatio, bool zoomCloser) {
    if (!status.snapshot || status.snapshot->surfaceGrid() == nullptr) {
        return std::unexpected("No planet available.");
    }
    const core::Vector3Double unitDirection = core::normalizeVector(targetDirection);
    const auto datum = engine::surfaceExplorer::sampleAuthoritativeSurfaceDatum(*status.snapshot, unitDirection);
    const std::uint32_t columnIndex =
        world::voronoiSphere::locateVoronoiCell(*status.snapshot->surfaceGrid(), unitDirection);
    const double contactRadius = std::max(0.0, datum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    viewport.view.selection = engine::planetView::Selection{
        .positionMeters = core::scaleVector(unitDirection, contactRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = 0.0,
        .followsSurfaceDepth = true,
    };

    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double longitudeRadians = longitudeDegrees * radiansPerDegree;
    const double latitudeRadians = latitudeDegrees * radiansPerDegree;

    if (flatMapActive) {
        viewport.view.flatCenterLongitudeRadians = longitudeRadians;
        viewport.view.flatCenterLatitudeRadians = latitudeRadians;
        if (zoomCloser) {
            viewport.view.flatZoom = std::max(viewport.view.flatZoom, 2.8);
        }
        viewport.view = engine::planetView::clampFlatMapView(viewport.view, aspectRatio);
    } else {
        viewport.view = engine::planetView::setViewSphericalAngles(viewport.view, -longitudeRadians, latitudeRadians);
        if (zoomCloser) {
            viewport.view.zoom = std::max(viewport.view.zoom, 1.8);
        }
    }
    presentation.prepared.reset();
    return {};
}

} // namespace

PlanetControl::Result PlanetControl::focusPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest, bool zoomCloser) {
    return applyFocusedPlanetaryTarget(viewport_, presentation_, read(), pointOfInterest.unitDirection,
                                       pointOfInterest.latitudeDegrees, pointOfInterest.longitudeDegrees,
                                       isFlatMapActive(), currentViewportAspectRatio(), zoomCloser);
}

PlanetControl::Result PlanetControl::travelToPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest) {
    if (surfaceSession_.surface.active) {
        return teleportSurface(pointOfInterest.unitDirection);
    }
    return enterLocalSurface(pointOfInterest.unitDirection);
}

PlanetControl::Result PlanetControl::focusArchetypePin(
    const engine::terrainArchetypes::PlanetArchetypePin& archetypePin, bool zoomCloser) {
    return applyFocusedPlanetaryTarget(viewport_, presentation_, read(), archetypePin.unitDirection,
                                       archetypePin.latitudeDegrees, archetypePin.longitudeDegrees, isFlatMapActive(),
                                       currentViewportAspectRatio(), zoomCloser);
}

PlanetControl::Result PlanetControl::travelToArchetypePin(
    const engine::terrainArchetypes::PlanetArchetypePin& archetypePin) {
    if (surfaceSession_.surface.active) {
        return teleportSurface(archetypePin.unitDirection);
    }
    return enterLocalSurface(archetypePin.unitDirection);
}

} // namespace derivean::application
