#pragma once
#include "voxel-stream/schema/FrameMetrics.hpp"
#include "voxel-stream/schema/RegionEntry.hpp"
#include "voxel-stream/schema/Source.hpp"
#include <vector>

namespace derivean::engine::voxelStream {
struct Frame {
    Source source;
    std::uint64_t selection;
    std::vector<RegionEntry> regions;
    FrameMetrics metrics;
};
} // namespace derivean::engine::voxelStream
