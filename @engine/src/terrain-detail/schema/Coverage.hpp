#pragma once
#include "terrain-detail/schema/Region.hpp"
#include "voxel-stream/schema/Source.hpp"
#include <cstddef>
#include <memory>
#include <vector>

namespace derivean::engine::terrainDetail {
// Complete exterior including cavities, independently drawable while native detail is pending.
// Empty regions are omitted. Each patch belongs to exactly one region, though their bounds can overlap.
struct Coverage {
    voxelStream::Source source;
    std::vector<std::shared_ptr<const Region>> regions;
    std::size_t triangleCount = 0;
    std::size_t reusedRegionCount = 0;
    std::size_t storageBytes = 0;
};
} // namespace derivean::engine::terrainDetail
