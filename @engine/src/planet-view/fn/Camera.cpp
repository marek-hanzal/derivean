#include "planet-view/fn/Camera.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-view/fn/PointValues.hpp"
#include <algorithm>
#include <limits>
#include <numbers>
#include <utility>

namespace derivean::engine::planetView {
namespace {
bool validZoom(double zoom) {
    return zoom >= minimumZoom && zoom <= maximumZoom;
}

bool validGlobe(const View& view) {
    return std::isfinite(view.longitudeRadians) && std::isfinite(view.latitudeRadians) && validZoom(view.zoom);
}

std::pair<double, double> unitCircle(double angleRadians) {
    // Exact quarter-turn controls must land on S01 contacts. A residual cosine at a pole
    // would move the center ray to a different tetrahedron when only longitude changes.
    constexpr double halfTurn = std::numbers::pi;
    const double angle = std::remainder(angleRadians, 2 * halfTurn);
    if (angle == 0 || std::abs(angle) == halfTurn) {
        return {angle == 0 ? 1 : -1, 0};
    }
    if (std::abs(angle) == halfTurn / 2) {
        return {0, std::copysign(1., angle)};
    }
    return {std::cos(angleRadians), std::sin(angleRadians)};
}

world::Vector3Double globeRight(const View& view) {
    const auto [cosine, sine] = unitCircle(view.longitudeRadians);
    return {-sine, cosine, 0};
}

world::Vector3Double globeDirection(const View& view) {
    const auto [horizontal, vertical] = unitCircle(view.latitudeRadians);
    const auto [cosine, sine] = unitCircle(view.longitudeRadians);
    return {horizontal * cosine, horizontal * sine, vertical};
}

double enclosingRadiusMeters(const Source& source) {
    double squaredRadius = 0;
    for (const auto& extent : source.matter->fields->extents) {
        for (const auto& vertex : extent.cornersMeters) {
            const auto displacement = world::subtractVectors(vertex, source.reference.centerOfMassMeters);
            squaredRadius = std::max(squaredRadius, world::computeVectorLengthSquared(displacement));
        }
    }
    return std::sqrt(squaredRadius);
}
} // namespace

std::expected<Section, std::string> makeSection(const Source& source, const View& view, double angleRadians) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(valid.error());
    }
    const double zoom = view.section ? view.section->zoom : 1;
    if (!std::isfinite(angleRadians) || !validZoom(zoom) || !validGlobe(view)) {
        return std::unexpected("invalid section angle or camera");
    }

    auto right = globeRight(view);
    auto up = world::computeCrossProduct(globeDirection(view), right);
    if (view.selection) {
        const auto radius = world::subtractVectors(view.selection->positionMeters, source.reference.centerOfMassMeters);
        const auto radial = radius == world::Vector3Double{} ? view.selection->centerDirection : radius;
        const auto axis = world::normalizeVector(radial);
        if (!world::finitePosition(axis) || !(world::computeVectorLengthSquared(axis) > 0)) {
            return std::unexpected("section requires a finite selection axis through the center");
        }
        // Choose a well-conditioned tangent even when the selected radius is parallel to screen right.
        const auto tangent = world::projectOntoTangentPlane(right, axis);
        right = world::computeVectorLengthSquared(tangent) >= 0.5
                    ? world::normalizeVector(tangent)
                    : world::normalizeVector(world::projectOntoTangentPlane(up, axis));
        up = axis;
    }
    const auto perpendicular = world::computeCrossProduct(up, right);
    const auto [cosine, sine] = unitCircle(angleRadians);
    return Section{world::addVectors(world::scaleVector(right, cosine), world::scaleVector(perpendicular, sine)), up,
                   angleRadians, zoom};
}

std::expected<Camera, std::string> makeCamera(const Source& source, const View& view, double aspectRatio) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(valid.error());
    }
    if (!validGlobe(view) || !std::isfinite(aspectRatio) || !(aspectRatio > 0)) {
        return std::unexpected("invalid globe orientation, zoom or aspect ratio");
    }
    auto toward = globeDirection(view);
    auto right = globeRight(view);
    double zoom = view.zoom;
    if (view.section) {
        const auto& section = *view.section;
        zoom = section.zoom;
        right = section.right;
        toward = world::orientedAreaVector(right, section.up);
        constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();
        if (!validZoom(zoom) || !std::isfinite(section.angleRadians) ||
            !(std::abs(world::computeVectorLengthSquared(right) - 1) <= tolerance) ||
            !(std::abs(world::computeVectorLengthSquared(section.up) - 1) <= tolerance) ||
            !(std::abs(world::computeDotProduct(right, section.up)) <= tolerance)) {
            return std::unexpected("invalid section basis, angle or zoom");
        }
    }
    toward = world::normalizeVector(toward);
    const auto up = world::normalizeVector(world::computeCrossProduct(toward, right));
    right = world::normalizeVector(world::orientedAreaVector(up, toward));

    // Fit the short viewport side to actual vertices with a 10% margin. Depth never depends on zoom or height zero.
    const double radiusMeters = enclosingRadiusMeters(source);
    const double heightMeters = 2.2 * radiusMeters / (zoom * std::min(aspectRatio, 1.0));
    const double widthMeters = heightMeters * aspectRatio;
    const double depthMeters = 4 * radiusMeters;
    if (!std::isfinite(widthMeters) || !std::isfinite(heightMeters) || !std::isfinite(depthMeters) ||
        !(widthMeters > 0 && heightMeters > 0 && depthMeters > 0)) {
        return std::unexpected("planet camera scale exceeds representable coordinates");
    }
    return Camera{source.reference.centerOfMassMeters, toward, right, up, widthMeters, heightMeters, depthMeters};
}

world::Vector3Double imagePosition(const Camera& camera, double horizontal, double vertical) {
    return world::addVectors(
        camera.centerMeters,
        world::addVectors(world::scaleVector(camera.right, (horizontal - 0.5) * camera.widthMeters),
                          world::scaleVector(camera.up, (0.5 - vertical) * camera.heightMeters)));
}

Ray cameraRay(const Camera& camera, double horizontal, double vertical) {
    const auto base = imagePosition(camera, horizontal, vertical);
    return {world::addVectors(base, world::scaleVector(camera.towardCamera, camera.depthMeters / 2)),
            world::scaleVector(camera.towardCamera, -1)};
}
} // namespace derivean::engine::planetView
