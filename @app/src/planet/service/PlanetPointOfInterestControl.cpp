#include "planet/service/PlanetControl.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::application {

PlanetControl::Result PlanetControl::focusPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest, bool zoomCloser) {
    const auto status = read();
    if (!status.snapshot || status.snapshot->surfaceGrid() == nullptr) {
        return std::unexpected("No planet available.");
    }
    const core::Vector3Double unitDirection = core::normalizeVector(pointOfInterest.unitDirection);
    const auto datum = engine::surfaceExplorer::sampleAuthoritativeSurfaceDatum(*status.snapshot, unitDirection);
    const std::uint32_t columnIndex =
        world::voronoiSphere::locateVoronoiCell(*status.snapshot->surfaceGrid(), unitDirection);
    const double contactRadius = std::max(0.0, datum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    viewport_.view.selection = engine::planetView::Selection{
        .positionMeters = core::scaleVector(unitDirection, contactRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = 0.0,
        .followsSurfaceDepth = true,
    };

    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double longitudeRadians = pointOfInterest.longitudeDegrees * radiansPerDegree;
    const double latitudeRadians = pointOfInterest.latitudeDegrees * radiansPerDegree;

    if (isFlatMapActive()) {
        viewport_.view.flatCenterLongitudeRadians = longitudeRadians;
        viewport_.view.flatCenterLatitudeRadians = latitudeRadians;
        if (zoomCloser) {
            viewport_.view.flatZoom = std::max(viewport_.view.flatZoom, 2.8);
        }
        viewport_.view = engine::planetView::clampFlatMapView(viewport_.view, currentViewportAspectRatio());
    } else {
        viewport_.view = engine::planetView::setViewSphericalAngles(viewport_.view, -longitudeRadians, latitudeRadians);
        if (zoomCloser) {
            viewport_.view.zoom = std::max(viewport_.view.zoom, 1.8);
        }
    }
    presentation_.prepared.reset();
    return {};
}

PlanetControl::Result PlanetControl::travelToPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest) {
    if (surfaceSession_.surface.active) {
        return teleportSurface(pointOfInterest.unitDirection);
    }
    return enterLocalSurface(pointOfInterest.unitDirection);
}

} // namespace derivean::application
