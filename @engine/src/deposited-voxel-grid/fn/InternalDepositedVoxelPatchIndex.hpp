#pragma once

#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"

namespace derivean::engine::depositedVoxelGrid::detail {

void insertDepositedVoxelColumn(DepositedVoxelChartPatch& patch, const DepositedVoxelColumn& newColumn);

void refreshDepositedVoxelPatchBounds(DepositedVoxelChartPatch& patch) noexcept;

} // namespace derivean::engine::depositedVoxelGrid::detail
