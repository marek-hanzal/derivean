#pragma once
#include "terrain-surface/schema/SurfaceTile.hpp"

namespace derivean::engine::test::terrainChecks {
void checkSurfacePage();
void checkSurfaceWords(voxelGrid::VoxelIndex page, const terrainDetail::SurfaceTile& tile,
                       std::vector<std::uint32_t>& packed);
} // namespace derivean::engine::test::terrainChecks
