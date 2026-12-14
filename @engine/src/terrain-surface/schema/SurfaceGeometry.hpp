#pragma once
#include "terrain-surface/schema/SurfaceCell.hpp"
#include "voxel-grid/schema/ExposedContribution.hpp"
#include <vector>

namespace derivean::engine::terrainDetail {
// Published geometry owns no revision. Sharing requires identical S01 geometry and
// point ordinals in the closed voxel halo. Resolve materials from SurfaceTile::source.
struct SurfaceGeometry {
    std::vector<SurfaceCell> cells;
    // Feed the indicated subspan to selectVoxelMaterial once per cell. For an isolated
    // plane all cells share one normalized unit weight for the same exposed point.
    std::vector<voxelGrid::ExposedContribution> exposures;
};
} // namespace derivean::engine::terrainDetail
