#pragma once

#include "world/type/VoxelWorld.hpp"

namespace derivean {

struct VoxelPiece {
    Voxels voxels;
    float mass;
    float friction;
};

struct CollapseResult {
    std::vector<VoxelPiece> pieces;
    std::vector<std::pair<Cell, Material>> loose; // individual loose or crushed voxels, with their original material
};

struct CollapseQueue {
    std::unordered_map<Cell, Cell, CellHash> waiting; // affected solid seed -> missing chunk to resolve first
};

CollapseResult collapse(VoxelWorld& world, std::vector<Cell>& changed, CollapseQueue* queue = nullptr, size_t first = 0);
CollapseResult retryCollapse(VoxelWorld& world, std::vector<Cell>& changed, CollapseQueue& queue);

} // namespace derivean
