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

Vector3Double orientedAreaVector(Vector3Double first, Vector3Double second) {
    // Kahan's determinant (credits.md, Algorithm 1). Recover the product residual
    // so an exact cancellation cannot leave a spurious normal on a shared face.
    const auto determinant = [](double firstLeft, double firstRight, double secondLeft, double secondRight) {
        const double product = secondLeft * secondRight;
        const double correction = std::fma(-secondLeft, secondRight, product);
        return std::fma(firstLeft, firstRight, -product) + correction;
    };
    return {determinant(first.coordinateY, second.coordinateZ, first.coordinateZ, second.coordinateY),
            determinant(first.coordinateZ, second.coordinateX, first.coordinateX, second.coordinateZ),
            determinant(first.coordinateX, second.coordinateY, first.coordinateY, second.coordinateX)};
}

std::array<BoundaryPlane, 4> volumePlanes(const MaterialVolume& volume) {
    std::array<BoundaryPlane, 4> planes;
    const auto& corners = volume.cornersMeters;
    for (std::size_t opposite = 0; opposite < 4; ++opposite) {
        // Canonical order gives neighbours the same arithmetic on their shared face.
        std::array face{corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4]};
        std::ranges::sort(face, {}, coordinates);
        const auto first = subtractVectors(face[1], face[0]);
        const auto second = subtractVectors(face[2], face[0]);
        auto normal = orientedAreaVector(first, second);
        if (computeDotProduct(normal, subtractVectors(corners[opposite], face[0])) < 0) {
            normal = scaleVector(normal, -1.0);
        }
        // Preserve the scale before cancellation, including rounding of the two edge differences.
        const Vector3Double absoluteProductSums{
            std::abs(first.coordinateY * second.coordinateZ) + std::abs(first.coordinateZ * second.coordinateY),
            std::abs(first.coordinateZ * second.coordinateX) + std::abs(first.coordinateX * second.coordinateZ),
            std::abs(first.coordinateX * second.coordinateY) + std::abs(first.coordinateY * second.coordinateX)};
        planes[opposite] = {face[0], normal, absoluteProductSums};
    }
    return planes;
}

} // namespace derivean::world
