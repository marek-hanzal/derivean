#pragma once
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::voxelCollision {

inline constexpr double MaximumShapeCoordinateMeters = 128.0;
inline constexpr double MaximumQueryCoordinateMeters = 1024.0;

[[nodiscard]] inline world::Vector3Double localCornerMeters(voxelGrid::VoxelIndex corner,
                                                            voxelGrid::VoxelIndex origin) {
    const auto offsetMeters = [](std::int64_t coordinate, std::int64_t reference) {
        const auto magnitude = [](std::int64_t higher, std::int64_t lower) {
            return static_cast<double>(static_cast<std::uint64_t>(higher) - static_cast<std::uint64_t>(lower)) *
                   voxelGrid::VoxelEdgeMeters;
        };
        return coordinate < reference ? -magnitude(reference, coordinate) : magnitude(coordinate, reference);
    };
    return {offsetMeters(corner.coordinateX, origin.coordinateX), offsetMeters(corner.coordinateY, origin.coordinateY),
            offsetMeters(corner.coordinateZ, origin.coordinateZ)};
}

} // namespace derivean::engine::voxelCollision
