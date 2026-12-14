#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-view/fn/Camera.hpp"
#include "planet-view/fn/PointValues.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <algorithm>
#include <limits>

namespace derivean::engine::planetView {
namespace {
std::expected<Selection, std::string> firstBoundary(const Source& source, const Ray& ray) {
    const auto reading = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    if (reading->crossings.empty()) {
        return std::unexpected("ray misses occupied matter");
    }
    const auto position = reading->crossings.front().positionMeters;
    const auto direction = world::subtractVectors(position, source.reference.centerOfMassMeters);
    return Selection{position, ray, direction, position};
}

std::expected<Selection, std::string> depthOrigin(const Source& source, const Selection& selection) {
    if (selection.surfaceRay && selection.anchorMeters) {
        const auto& ray = *selection.surfaceRay;
        const auto reading = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
        if (!reading) {
            return std::unexpected(reading.error());
        }
        const auto anchor = *selection.anchorMeters;
        if (std::ranges::find(reading->crossings, anchor, &world::SurfaceCrossing::positionMeters) !=
            reading->crossings.end()) {
            return Selection{anchor, ray, selection.centerDirection, anchor};
        }
    }
    // A changed boundary cannot drag the old site. Find a new depth origin on its own radius.
    const auto point = world::readPosition(source.matter, selection.positionMeters);
    if (!point) {
        return std::unexpected(point.error());
    }
    if (!point->material) {
        return std::unexpected("depth requires a selected surface or an occupied position");
    }
    const auto relative = world::subtractVectors(selection.positionMeters, source.reference.centerOfMassMeters);
    const auto outward = relative == world::Vector3Double{} ? selection.centerDirection : relative;
    return firstBoundary(source, {selection.positionMeters, outward});
}
} // namespace

std::expected<Selection, std::string> pick(const Source& source, const View& view, double aspectRatio,
                                           double horizontal, double vertical) {
    if (!(horizontal >= 0 && horizontal <= 1 && vertical >= 0 && vertical <= 1)) {
        return std::unexpected("planet viewport coordinates must be in [0,1]");
    }
    const auto camera = makeCamera(source, view, aspectRatio);
    if (!camera) {
        return std::unexpected(camera.error());
    }
    if (!view.section) {
        return firstBoundary(source, cameraRay(*camera, horizontal, vertical));
    }
    // The orthographic ray meets the cut at its image-plane position, even in a gap.
    auto position = imagePosition(*camera, horizontal, vertical);
    if (!world::finitePosition(position)) {
        return std::unexpected("section selection exceeds representable coordinates");
    }
    // Canceling the pan at the projected center can leave a residual with an arbitrary radial direction.
    const auto center = source.reference.centerOfMassMeters;
    if (world::computeVectorLength(world::subtractVectors(position, center)) <=
        sectionToleranceMeters(center, camera->depthMeters / 4)) {
        position = center;
    }
    return Selection{position, {}, camera->up, position};
}

std::expected<Selection, std::string> atDepth(const Source& source, const Selection& selection, double depthMeters) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(valid.error());
    }
    if (!std::isfinite(depthMeters) || depthMeters < 0 || !world::finitePosition(selection.positionMeters)) {
        return std::unexpected("depth requires a finite position and nonnegative meters");
    }
    auto origin = depthOrigin(source, selection);
    if (!origin || depthMeters == 0) {
        return origin;
    }
    const auto center = source.reference.centerOfMassMeters;
    const auto radial = world::subtractVectors(origin->positionMeters, center);
    const double radiusMeters = std::hypot(radial.coordinateX, radial.coordinateY, radial.coordinateZ);
    // A ray from the center through a rounded boundary can end at a neighboring representable radius.
    // Accept roundoff of both radial lengths only at this control endpoint. Do not shift S01 measurements.
    const double remainingMeters = radiusMeters - depthMeters;
    const double endpointToleranceMeters = 8 * std::numeric_limits<double>::epsilon() * radiusMeters;
    if (!std::isfinite(radiusMeters) || !(radiusMeters > 0) || remainingMeters < -endpointToleranceMeters) {
        return std::unexpected("requested depth exceeds the distance to the center of mass");
    }
    origin->centerDirection = radial;
    origin->positionMeters =
        remainingMeters <= endpointToleranceMeters
            ? center
            : world::addVectors(center, world::scaleVector(radial, remainingMeters / radiusMeters));
    return origin;
}
} // namespace derivean::engine::planetView
