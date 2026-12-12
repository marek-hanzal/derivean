#pragma once

#include "world-vector/fn/GeographicTangents.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/fn/IntersectCube.hpp"
#include "world-voxel/schema/VoxelProbe.hpp"

#include <cmath>
#include <numbers>

namespace derivean::world {

// East, north, up. Intrinsic right-handed rotations about up, then north, then east.
[[nodiscard]] inline MetricCube probeCube(const WorldGrid& grid, const Vector3Double& direction, double depthMeters,
                                          const VoxelProbe& probe = {}) {
    const auto up = normalizeVector(direction);
    MetricCube cube{scaleVector(up, grid.planetRadiusMeters - depthMeters), {}, probe.edgeMeters};
    auto& [east, north, vertical] = cube.axes;
    vertical = up;
    computeGeographicEastNorthTangents(up, east, north);
    const auto rotate = [](auto& first, auto& second, double degrees) {
        const double radians = std::remainder(degrees, 360.) * (std::numbers::pi / 180.);
        const double sine = std::sin(radians), cosine = std::cos(radians);
        const auto rotated = addVectors(scaleVector(first, cosine), scaleVector(second, sine));
        second = subtractVectors(scaleVector(second, cosine), scaleVector(first, sine));
        first = rotated;
    };
    rotate(east, north, probe.yawDegrees);
    rotate(vertical, east, probe.pitchDegrees);
    rotate(north, vertical, probe.rollDegrees);
    return cube;
}

} // namespace derivean::world
