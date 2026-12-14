#include "planet/map/fn/MapMarker.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-view/fn/Camera.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <limits>

namespace derivean::application {
namespace {
std::optional<double> screenHeading(const engine::planetView::Camera& camera, world::Vector3Double radial,
                                    world::Vector3Double forward) {
    const auto tangent = world::projectOntoTangentPlane(forward, radial);
    const double horizontal = world::computeDotProduct(tangent, camera.right);
    const double vertical = world::computeDotProduct(tangent, camera.up);
    // A unit look vector can lose all transverse precision at nadir or at the limb.
    if (!(std::hypot(horizontal, vertical) > 128 * std::numeric_limits<double>::epsilon())) {
        return {};
    }
    return std::atan2(horizontal, vertical);
}
} // namespace

MapMarker projectMapObserver(const engine::planetView::Source& source, const engine::planetView::Projection& projection,
                             const engine::planetView::Ray& observer) {
    MapMarker marker;
    if (!source.matter || projection.fields != source.matter->fields) {
        return marker;
    }
    const auto point = world::readPosition(source.matter, observer.originMeters);
    if (!point || point->quality == world::QueryNumericalQuality::unresolved) {
        return marker;
    }
    marker.insideMatter = point->material.has_value();
    if (projection.section) {
        marker.visibility = MapVisibility::section;
        return marker;
    }
    const auto& camera = projection.camera;
    const auto center = source.reference.centerOfMassMeters;
    const auto offset = world::subtractVectors(observer.originMeters, center);
    const auto distance = std::hypot(offset.coordinateX, offset.coordinateY, offset.coordinateZ);
    if (!(distance > 0) || !std::isfinite(distance)) {
        return marker;
    }
    const auto radial = world::scaleVector(offset, 1 / distance);
    // The globe near plane is twice the bounding radius. Start there even for a distant observer.
    const auto origin = world::addVectors(center, world::scaleVector(radial, camera.depthMeters / 2));
    const auto surface = world::readSurfaceRay(source.matter, origin, world::scaleVector(radial, -1));
    if (!surface) {
        return marker;
    }
    if (surface->crossings.empty() || !surface->crossings.front().entering ||
        surface->crossings.front().distanceMeters >= camera.depthMeters / 2) {
        marker.visibility = MapVisibility::noSurface;
        return marker;
    }
    marker.surfaceMeters = surface->crossings.front().positionMeters;
    const auto relative = world::subtractVectors(*marker.surfaceMeters, camera.centerMeters);
    const double horizontal = 0.5 + world::computeDotProduct(relative, camera.right) / camera.widthMeters;
    const double vertical = 0.5 - world::computeDotProduct(relative, camera.up) / camera.heightMeters;
    if (!(horizontal >= 0 && horizontal < 1 && vertical >= 0 && vertical < 1)) {
        marker.visibility = MapVisibility::outside;
        return marker;
    }
    const auto ray = engine::planetView::cameraRay(camera, horizontal, vertical);
    const auto visibility = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
    if (!visibility) {
        return marker;
    }
    const double depth = camera.depthMeters / 2 - world::computeDotProduct(relative, camera.towardCamera);
    const double tolerance = 128 * std::numeric_limits<double>::epsilon() * camera.depthMeters;
    if (!visibility->crossings.empty() && visibility->crossings.front().distanceMeters + tolerance < depth) {
        marker.visibility = MapVisibility::occluded;
        return marker;
    }
    marker.visibility = MapVisibility::visible;
    marker.location = {horizontal, vertical};
    marker.headingRadians = screenHeading(camera, radial, observer.direction);
    return marker;
}
} // namespace derivean::application
