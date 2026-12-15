#pragma once
#include <cstddef>
#include <memory>

namespace derivean::engine::voxelGrid {
struct Geometry;
}

namespace derivean::engine::voxelStream {
struct RegionProduct {
    std::shared_ptr<const voxelGrid::Geometry> geometry;
    std::size_t surfaceFaceCount = 0;
    std::size_t geometryBytes = 0;
    double geometryMilliseconds = 0.0;
};
} // namespace derivean::engine::voxelStream
