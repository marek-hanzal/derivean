#pragma once
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include <vector>

namespace derivean::engine::voxelStream {
struct RegionPlan {
    std::vector<RegionCoordinate> visible;
    std::vector<RegionCoordinate> ahead;
};
} // namespace derivean::engine::voxelStream
