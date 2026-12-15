#include "matter/fn/MaterialFields.hpp"
#include "planet/service/PlanetControl.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::application {

PlanetControl::Result PlanetControl::focusPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest, bool zoomCloser) {
    const auto status = read();
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter) {
        return std::unexpected("No planet available.");
    }
    const auto surface =
        world::querySurfaceAtDirection(*status.snapshot->sample->matter, pointOfInterest.unitDirection);
    const double contactRadius = std::max(0.0, surface.surfaceRadiusMeters * (1.0 - 1.0e-12));
    view_.selection = engine::planetView::Selection{
        .positionMeters = core::scaleVector(surface.unitDirection, contactRadius),
        .surfaceDirectionUnit = surface.unitDirection,
        .columnIndex = surface.columnIndex,
        .depthMeters = 0.0,
    };

    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double longitudeRadians = pointOfInterest.longitudeDegrees * radiansPerDegree;
    const double latitudeRadians = pointOfInterest.latitudeDegrees * radiansPerDegree;

    if (isFlatMapActive()) {
        view_.flatCenterLongitudeRadians = longitudeRadians;
        view_.flatCenterLatitudeRadians = latitudeRadians;
        if (zoomCloser) {
            view_.flatZoom = std::max(view_.flatZoom, 2.8);
        }
        view_ = engine::planetView::clampFlatMapView(view_, currentViewportAspectRatio());
    } else {
        view_ = engine::planetView::setViewSphericalAngles(view_, -longitudeRadians, latitudeRadians);
        if (zoomCloser) {
            view_.zoom = std::max(view_.zoom, 1.8);
        }
    }
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::travelToPointOfInterest(
    const engine::planetPointOfInterest::PlanetPointOfInterest& pointOfInterest) {
    if (surface_.active) {
        return teleportSurface(pointOfInterest.unitDirection);
    }
    return enterLocalSurface(pointOfInterest.unitDirection);
}

} // namespace derivean::application
