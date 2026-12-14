#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <cmath>
#include <limits>

namespace derivean::engine::voxelGrid {
namespace {
// World-space binary64 must distinguish every integer endpoint of a voxel and its neighbours.
constexpr std::int64_t ExactCornerLimit =
    static_cast<std::int64_t>(std::uint64_t{1} << static_cast<unsigned>(std::numeric_limits<double>::digits));

bool validGeometryInterval(std::int64_t lower, std::int64_t upper) {
    return lower > -ExactCornerLimit && upper < ExactCornerLimit && upper > lower &&
           upper - lower <= MaximumBoxEdgeVoxels;
}

bool insideIndexDomain(double scaledCoordinate) {
    return scaledCoordinate >= -static_cast<double>(ExactCornerLimit) &&
           scaledCoordinate < static_cast<double>(ExactCornerLimit);
}
} // namespace

std::optional<VoxelIndex> voxelIndexAt(world::Vector3Double positionMeters) {
    const double scaledCoordinateX = positionMeters.coordinateX * VoxelsPerMeter;
    const double scaledCoordinateY = positionMeters.coordinateY * VoxelsPerMeter;
    const double scaledCoordinateZ = positionMeters.coordinateZ * VoxelsPerMeter;
    if (!insideIndexDomain(scaledCoordinateX) || !insideIndexDomain(scaledCoordinateY) ||
        !insideIndexDomain(scaledCoordinateZ)) {
        return std::nullopt;
    }
    return VoxelIndex{static_cast<std::int64_t>(std::floor(scaledCoordinateX)),
                      static_cast<std::int64_t>(std::floor(scaledCoordinateY)),
                      static_cast<std::int64_t>(std::floor(scaledCoordinateZ))};
}

world::Vector3Double voxelCornerMeters(VoxelIndex index) {
    return {static_cast<double>(index.coordinateX) * VoxelEdgeMeters,
            static_cast<double>(index.coordinateY) * VoxelEdgeMeters,
            static_cast<double>(index.coordinateZ) * VoxelEdgeMeters};
}

bool containsVoxel(VoxelBox box, VoxelIndex index) {
    return index.coordinateX >= box.lower.coordinateX && index.coordinateX < box.upper.coordinateX &&
           index.coordinateY >= box.lower.coordinateY && index.coordinateY < box.upper.coordinateY &&
           index.coordinateZ >= box.lower.coordinateZ && index.coordinateZ < box.upper.coordinateZ;
}

bool validGeometryBox(VoxelBox box) {
    return validGeometryInterval(box.lower.coordinateX, box.upper.coordinateX) &&
           validGeometryInterval(box.lower.coordinateY, box.upper.coordinateY) &&
           validGeometryInterval(box.lower.coordinateZ, box.upper.coordinateZ);
}

VoxelBox haloBox(VoxelBox box) {
    return {{box.lower.coordinateX - 1, box.lower.coordinateY - 1, box.lower.coordinateZ - 1},
            {box.upper.coordinateX + 1, box.upper.coordinateY + 1, box.upper.coordinateZ + 1}};
}

world::SpaceBox voxelSpaceBox(VoxelBox box) {
    return {voxelCornerMeters(box.lower), voxelCornerMeters(box.upper)};
}

world::SpaceBox singleVoxelSpaceBox(VoxelIndex index) {
    return voxelSpaceBox({index, {index.coordinateX + 1, index.coordinateY + 1, index.coordinateZ + 1}});
}
} // namespace derivean::engine::voxelGrid
