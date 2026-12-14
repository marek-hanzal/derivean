#pragma once
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-stream/schema/PublicationMetrics.hpp"
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include "voxel-stream/schema/Source.hpp"

namespace derivean::engine::voxelCollision {
class CollisionSnapshot;
}

namespace derivean::engine::voxelStream {
struct Publication {
    Source source;
    std::uint64_t selection;
    std::vector<RegionCoordinate> requestedRegions;
    PublicationMetrics metrics;

    // Ready only when collision is present. Every region is then present, including known empty regions.
    std::vector<std::shared_ptr<const voxelGrid::Geometry>> regions;
    std::shared_ptr<const voxelCollision::CollisionSnapshot> collision;
    std::string error;
};
} // namespace derivean::engine::voxelStream
