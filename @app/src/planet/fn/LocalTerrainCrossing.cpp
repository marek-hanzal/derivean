#include "planet/fn/LocalTerrainCrossing.hpp"

#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::application {
namespace {
bool includesAxis(double lower, double position) {
    using engine::voxelGrid::VoxelEdgeMeters;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const double upper = lower + VoxelEdgeMeters;
    const double adjacentLower = std::nextafter(lower, -infinity);
    const double adjacentUpper = std::nextafter(upper, infinity);
    // The independently rounded S01 crossing can differ by one representable coordinate at an oblique voxel edge.
    // Preserve the reported S01 position and never expand the match by a whole voxel.
    const double minimum = lower - adjacentLower < VoxelEdgeMeters ? adjacentLower : lower;
    const double maximum = adjacentUpper - upper < VoxelEdgeMeters ? adjacentUpper : upper;
    return position >= minimum && position <= maximum;
}
} // namespace

const world::SurfaceCrossing* findLocalTerrainCrossing(std::span<const world::SurfaceCrossing> crossings,
                                                       world::Vector3Double voxelCornerMeters,
                                                       double maximumDistanceMeters) {
    const auto crossing = std::ranges::find_if(crossings, [&](const auto& boundary) {
        const auto position = boundary.positionMeters;
        return boundary.distanceMeters <= maximumDistanceMeters &&
               includesAxis(voxelCornerMeters.coordinateX, position.coordinateX) &&
               includesAxis(voxelCornerMeters.coordinateY, position.coordinateY) &&
               includesAxis(voxelCornerMeters.coordinateZ, position.coordinateZ);
    });
    return crossing == crossings.end() ? nullptr : &*crossing;
}
} // namespace derivean::application
