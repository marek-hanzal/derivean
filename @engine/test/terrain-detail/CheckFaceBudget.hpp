#pragma once
#include "camera/schema/FlightView.hpp"
#include "terrain-detail/schema/Coverage.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"

namespace derivean::engine::test::terrainChecks {
void checkFaceBudget(const terrainDetail::Coverage& coverage, const camera::FlightView& view,
                     voxelGrid::VoxelIndex lower, std::size_t requestedBefore);
} // namespace derivean::engine::test::terrainChecks
