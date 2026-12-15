#pragma once
#include "local-matter/fn/ReadLocalMatter.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include <cstdint>
#include <vector>

namespace derivean::engine::voxelGrid {
// Reuse on one worker. A single positive contribution needs no region lookup or allocation.
struct VolumeContactScratch {
    std::uint16_t singlePoint = 0;
    std::vector<std::uint16_t> points;
    std::vector<std::uint16_t> parents;
    world::LocalMatter region;
    VoxelBox box{};
};
} // namespace derivean::engine::voxelGrid
