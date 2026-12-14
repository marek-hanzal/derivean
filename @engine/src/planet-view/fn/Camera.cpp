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

constexpr double basisTolerance = 64 * std::numeric_limits<double>::epsilon();

bool validFrame(world::Vector3Double right, world::Vector3Double up, double angleRadians) {
    return std::isfinite(angleRadians) && std::abs(world::computeVectorLengthSquared(right) - 1) <= basisTolerance &&
           std::abs(world::computeVectorLengthSquared(up) - 1) <= basisTolerance &&
           std::abs(world::computeDotProduct(right, up)) <= basisTolerance;
}

bool validSection(const Section& section) {
    const auto& start = section.rotation;
    return validZoom(section.zoom) && std::isfinite(section.offsetMeters.horizontal) &&
           std::isfinite(section.offsetMeters.vertical) &&
           validFrame(section.right, section.up, section.angleRadians) &&
           (!start || validFrame(start->right, start->up, start->angleRadians));
}

world::Vector3Double pivotAxis(const SectionRotation& start) {
    // Resolve the center fallback in the original plane. A turn can bring an unrelated
    // outward direction into the current plane without changing the selected site.
    const auto normal = world::orientedAreaVector(start.right, start.up);
    if (start.atCenter && std::abs(world::computeDotProduct(normal, start.direction)) > basisTolerance) {
        return start.up;
    }
    // A site within the distance tolerance can still have a large angular error near C.
    const auto across = world::scaleVector(start.right, world::computeDotProduct(start.right, start.direction));
    const auto above = world::scaleVector(start.up, world::computeDotProduct(start.up, start.direction));
    const auto projected = world::addVectors(across, above);
    return world::computeVectorLengthSquared(projected) > 0 ? world::normalizeVector(projected) : start.up;
}

Section turnSection(const Section& section, world::Vector3Double direction, bool atCenter, double angleRadians) {
    if (angleRadians == section.angleRadians) {
        return section;
    }
    const auto start =
        section.rotation && section.rotation->direction == direction && section.rotation->atCenter == atCenter
            ? *section.rotation
            : SectionRotation{direction, section.right, section.up, section.angleRadians, atCenter};
    constexpr double turn = 2 * std::numbers::pi;
    const auto [cosine, sine] =
        unitCircle(std::remainder(angleRadians, turn) - std::remainder(start.angleRadians, turn));
    if (cosine == 1 && sine == 0) {
        return {start.right, start.up, angleRadians, section.zoom, start, section.offsetMeters};
    }
    const auto axis = pivotAxis(start);
    // Rotate the component transverse to the selected radius, preserving the site's screen coordinates.
    const auto rotate = [&](world::Vector3Double vector) {
        const auto parallel = world::scaleVector(axis, world::computeDotProduct(axis, vector));
        const auto transverse = world::subtractVectors(vector, parallel);
        const auto perpendicular = world::computeCrossProduct(axis, transverse);
        return world::addVectors(parallel, world::addVectors(world::scaleVector(transverse, cosine),
                                                             world::scaleVector(perpendicular, sine)));
    };
    const auto right = world::normalizeVector(rotate(start.right));
    const auto normal = world::normalizeVector(world::orientedAreaVector(right, rotate(start.up)));
    return {right, world::computeCrossProduct(normal, right), angleRadians, section.zoom, start, section.offsetMeters};
}
} // namespace

double sectionToleranceMeters(world::Vector3Double centerMeters, double scaleMeters) {
    return basisTolerance * std::max(scaleMeters, world::computeVectorLength(centerMeters));
}

std::expected<Section, std::string> makeSection(const Source& source, const View& view, double angleRadians) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(valid.error());
    }
    if (!std::isfinite(angleRadians) || !validGlobe(view) || (view.section && !validSection(*view.section))) {
        return std::unexpected("invalid section angle or camera");
    }

    auto right = globeRight(view);
    const auto up = world::computeCrossProduct(globeDirection(view), right);
    const auto radius =
        view.selection ? world::subtractVectors(view.selection->positionMeters, source.reference.centerOfMassMeters)
                       : world::Vector3Double{};
    // A pick near C can cancel a large camera offset. Test the plane in meters before
    // normalizing the radius, which would magnify that roundoff into an arbitrary angle.
    const double radiusMeters = world::computeVectorLength(radius);
    const double toleranceMeters = view.section
                                       ? sectionToleranceMeters(source.reference.centerOfMassMeters,
                                                                std::max(radiusMeters, enclosingRadiusMeters(source)))
                                       : 0;
    const bool atCenter = radiusMeters <= toleranceMeters;
    const auto outward = view.selection ? view.selection->centerDirection : up;
    const auto axis = world::normalizeVector(atCenter ? outward : radius);
    if (!std::isfinite(radiusMeters) || !world::finitePosition(axis) ||
        !(world::computeVectorLengthSquared(axis) > 0)) {
        return std::unexpected("section requires a finite selection axis through the center");
    }

    if (view.section) {
        const auto& section = *view.section;
        const auto normal = world::orientedAreaVector(section.right, section.up);
        if (atCenter || std::abs(world::computeDotProduct(normal, radius)) <= toleranceMeters) {
            return turnSection(section, axis, atCenter, angleRadians);
        }
    }

    // Only opening a cut or selecting a site outside its plane needs a fresh basis.
    if (view.selection) {
        const auto tangent = world::projectOntoTangentPlane(right, axis);
        right = world::computeVectorLengthSquared(tangent) >= 0.5
                    ? world::normalizeVector(tangent)
                    : world::normalizeVector(world::projectOntoTangentPlane(up, axis));
    }
    const double zoom = view.section ? view.section->zoom : 1;
    const double offsetMeters = zoom > 1 ? radiusMeters * (1 - 1 / zoom) : 0;
    return turnSection({right, axis, 0, zoom, {}, {0, offsetMeters}}, axis, atCenter, angleRadians);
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
        if (!validSection(section)) {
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
    auto center = source.reference.centerOfMassMeters;
    if (view.section) {
        const auto offset = view.section->offsetMeters;
        center = world::addVectors(center, world::addVectors(world::scaleVector(right, offset.horizontal),
                                                             world::scaleVector(up, offset.vertical)));
        if (!world::finitePosition(center)) {
            return std::unexpected("unrepresentable section center");
        }
    }
    return Camera{center, toward, right, up, widthMeters, heightMeters, depthMeters};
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
