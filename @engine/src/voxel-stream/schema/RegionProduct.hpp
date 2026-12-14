#pragma once
#include <cstddef>
#include <memory>

namespace derivean::engine::voxelGrid {
struct RegionGeometry;
}

namespace derivean::engine::voxelCollision {
class RegionCollision;
}

namespace derivean::engine::voxelStream {
struct RegionProduct {
    std::shared_ptr<const voxelGrid::RegionGeometry> geometry;
    std::shared_ptr<const voxelCollision::RegionCollision> collision;
    std::size_t surfaceFaceCount = 0;
    double geometryMilliseconds = 0.0;
    double collisionMilliseconds = 0.0;
};
} // namespace derivean::engine::voxelStream
