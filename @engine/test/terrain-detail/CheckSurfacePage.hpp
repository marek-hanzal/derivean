#pragma once
#include "terrain-surface/schema/SurfaceTile.hpp"
#include <memory_resource>

namespace derivean::engine::test::terrainChecks {
void checkSurfacePage();
void checkPageAdmission();
void checkSurfaceOwners();
void checkSurfaceWords(voxelGrid::VoxelIndex page, const terrainDetail::SurfaceTile& tile,
                       std::pmr::vector<std::uint32_t>& packed);
} // namespace derivean::engine::test::terrainChecks
