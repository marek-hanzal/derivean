#include "material-geometry/fn/VolumeGeometry.hpp"

#include <algorithm>
#include <tuple>

namespace derivean::world {

bool finitePosition(Vector3Double position) {
    return std::isfinite(position.coordinateX) && std::isfinite(position.coordinateY) &&
           std::isfinite(position.coordinateZ);
}

double boxVolume(SpaceBox box) {
    const auto size = subtractVectors(box.upperMeters, box.lowerMeters);
    return size.coordinateX * size.coordinateY * size.coordinateZ;
}

bool validBox(SpaceBox box) {
    const auto size = subtractVectors(box.upperMeters, box.lowerMeters);
    return size.coordinateX > 0 && size.coordinateY > 0 && size.coordinateZ > 0 && std::isfinite(boxVolume(box)) &&
           boxVolume(box) > 0;
}

SpaceBox volumeBounds(const MaterialVolume& volume) {
    const auto& corners = volume.cornersMeters;
    SpaceBox bounds{corners.front(), corners.front()};
    for (const auto& corner : corners) {
        for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
            bounds.lowerMeters.*component = std::min(bounds.lowerMeters.*component, corner.*component);
            bounds.upperMeters.*component = std::max(bounds.upperMeters.*component, corner.*component);
        }
    }
    return bounds;
}

Vector3Double volumeCentroid(const MaterialVolume& volume) {
    const auto& corners = volume.cornersMeters;
    Vector3Double offset{};
    for (const auto& corner : corners) {
        offset = addVectors(offset, subtractVectors(corner, corners.front()));
    }
    return addVectors(corners.front(), scaleVector(offset, 0.25));
}

double materialVolumeCubicMeters(const MaterialVolume& volume) {
    const auto& corners = volume.cornersMeters;
    return std::abs(computeDotProduct(
               subtractVectors(corners[1], corners[0]),
               computeCrossProduct(subtractVectors(corners[2], corners[0]), subtractVectors(corners[3], corners[0])))) /
           6.0;
}

namespace {
auto coordinates(Vector3Double position) {
    return std::tuple{position.coordinateX, position.coordinateY, position.coordinateZ};
}
} // namespace

std::array<BoundaryPlane, 4> volumePlanes(const MaterialVolume& volume) {
    std::array<BoundaryPlane, 4> planes;
    const auto& corners = volume.cornersMeters;
    for (std::size_t opposite = 0; opposite < 4; ++opposite) {
        // Canonical order gives neighbours the same arithmetic on their shared face.
        std::array face{corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4]};
        std::ranges::sort(face, {}, coordinates);
        auto normal = computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0]));
        if (computeDotProduct(normal, subtractVectors(corners[opposite], face[0])) < 0) {
            normal = scaleVector(normal, -1.0);
        }
        planes[opposite] = {face[0], normal};
    }
    return planes;
}

bool containsPosition(const MaterialVolume& volume, Vector3Double position) {
    for (const auto& plane : volumePlanes(volume)) {
        const double value = planeEvaluation(plane, position);
        // An infinitesimal step toward +X, then +Y, then +Z selects one owner on shared faces and edges.
        if (value < 0 || (value == 0 && coordinates(plane.inward) < coordinates({}))) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::world
