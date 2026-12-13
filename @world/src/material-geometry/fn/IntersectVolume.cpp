#include "material-geometry/fn/VolumeGeometry.hpp"

#include <algorithm>
#include <span>

namespace derivean::world {
namespace {

struct BoxPlane {
    double Vector3Double::* coordinate;
    double limit;
    bool keepAbove;
};

using RemainingPlanes = std::span<const BoxPlane>;

// Clip in local coordinates. Each cut of a tetrahedron leaves a smaller tetrahedron or
// a triangular prism (possibly degenerate). See the derivation in docs/matter.md.
double clippedVolume(const MaterialVolume& volume, RemainingPlanes planes) {
    if (planes.empty()) {
        return materialVolumeCubicMeters(volume);
    }
    const auto plane = planes.front();
    const auto remaining = planes.subspan(1);
    std::array<Vector3Double, 4> sorted;
    std::size_t inside = 0;
    std::size_t outside = 4;
    for (const auto& corner : volume.cornersMeters) {
        const double value = corner.*plane.coordinate;
        if (plane.keepAbove ? value > plane.limit : value < plane.limit) {
            sorted[inside++] = corner;
        } else {
            sorted[--outside] = corner;
        }
    }
    if (inside == 0) {
        return 0;
    }
    if (inside == 4) {
        return clippedVolume(volume, remaining);
    }
    const auto cut = [&](std::size_t kept, std::size_t rejected) {
        const auto start = sorted[kept];
        const auto end = sorted[rejected];
        if (end.*plane.coordinate == plane.limit) {
            return end;
        }
        const auto direction = subtractVectors(end, start);
        Vector3Double intersection = addVectors(
            start, scaleVector(direction, (plane.limit - start.*plane.coordinate) / (direction.*plane.coordinate)));
        intersection.*plane.coordinate = plane.limit;
        return intersection;
    };
    if (inside == 1) {
        return clippedVolume({{sorted[0], cut(0, 1), cut(0, 2), cut(0, 3)}}, remaining);
    }

    const auto prism = [&](Vector3Double first, Vector3Double second, Vector3Double third, Vector3Double firstEnd,
                           Vector3Double secondEnd, Vector3Double thirdEnd) {
        return clippedVolume({{first, second, third, firstEnd}}, remaining) +
               clippedVolume({{second, third, firstEnd, secondEnd}}, remaining) +
               clippedVolume({{third, firstEnd, secondEnd, thirdEnd}}, remaining);
    };
    if (inside == 2) {
        return prism(sorted[0], cut(0, 2), cut(0, 3), sorted[1], cut(1, 2), cut(1, 3));
    }
    return prism(sorted[0], sorted[1], sorted[2], cut(0, 3), cut(1, 3), cut(2, 3));
}

} // namespace

double intersectVolume(const MaterialVolume& volume, SpaceBox box) {
    const auto bounds = volumeBounds(volume);
    const auto origin = volume.cornersMeters.front();
    std::array<BoxPlane, 6> planes;
    std::size_t count = 0;
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (bounds.upperMeters.*component <= box.lowerMeters.*component ||
            bounds.lowerMeters.*component >= box.upperMeters.*component) {
            return 0;
        }
        if (bounds.lowerMeters.*component < box.lowerMeters.*component) {
            planes[count++] = {component, box.lowerMeters.*component - origin.*component, true};
        }
        if (bounds.upperMeters.*component > box.upperMeters.*component) {
            planes[count++] = {component, box.upperMeters.*component - origin.*component, false};
        }
    }
    MaterialVolume local = volume;
    for (auto& corner : local.cornersMeters) {
        corner = subtractVectors(corner, origin);
    }
    return clippedVolume(local, RemainingPlanes(planes).first(count));
}
} // namespace derivean::world
