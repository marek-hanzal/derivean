#pragma once
#include "terrain-surface/schema/SurfaceCell.hpp"
#include "voxel-grid/schema/ExposedContribution.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-stream/schema/Source.hpp"

namespace derivean::engine::terrainDetail {
// Display-only. Absence of a face carries no information about collision or occupancy.
struct SurfaceTile {
    voxelStream::Source source;
    voxelGrid::VoxelBox box;
    std::vector<SurfaceCell> cells;
    // Feed the indicated subspan to selectVoxelMaterial once per cell. For an isolated
    // plane all cells share one normalized unit weight for the same exposed point.
    std::vector<voxelGrid::ExposedContribution> exposures;
    std::size_t faceCount = 0;
    std::size_t storageBytes = 0;
    bool singlePlane = false;
};
} // namespace derivean::engine::terrainDetail
