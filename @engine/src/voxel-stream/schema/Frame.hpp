#pragma once
#include "voxel-stream/schema/FrameMetrics.hpp"
#include "voxel-stream/schema/RegionEntry.hpp"
#include "voxel-stream/schema/Source.hpp"

namespace derivean::engine::voxelCollision {
class CollisionSnapshot;
}

namespace derivean::engine::voxelStream {
struct Frame {
    Source source;
    std::uint64_t selection;
    FrameMetrics metrics;

    // The complete frame has both its regions and a collision snapshot, including for known empty space.
    std::vector<RegionEntry> regions;
    std::shared_ptr<const voxelCollision::CollisionSnapshot> collision;
    std::string error;
};
} // namespace derivean::engine::voxelStream
