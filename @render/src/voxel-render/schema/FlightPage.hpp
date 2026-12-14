#pragma once
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include <memory>

namespace derivean::engine::terrainDetail {
struct SurfaceTile;
}

namespace derivean::render {
struct FlightPage {
    engine::voxelGrid::VoxelIndex origin;
    std::vector<std::shared_ptr<const engine::terrainDetail::SurfaceTile>> tiles;
    std::vector<engine::voxelGrid::VoxelBox> excluded;
    std::shared_ptr<const VoxelTerrain> appearance;
};
} // namespace derivean::render
