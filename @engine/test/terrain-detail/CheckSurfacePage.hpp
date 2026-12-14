#pragma once
#include "terrain-surface/schema/SurfaceTile.hpp"

namespace derivean::engine::test::terrainChecks {
void checkSurfacePage();
void checkSurfaceWords(voxelGrid::VoxelIndex page, const terrainDetail::SurfaceTile& tile);
} // namespace derivean::engine::test::terrainChecks
