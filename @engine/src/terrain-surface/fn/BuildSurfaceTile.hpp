#pragma once
#include "terrain-detail/schema/Coverage.hpp"
#include "terrain-surface/schema/SurfaceTile.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::terrainDetail {
inline constexpr auto surfaceEdgeVoxels = voxelGrid::MaximumBoxEdgeVoxels;

[[nodiscard]] std::expected<SurfaceTile, std::string> buildSurfaceTile(const Coverage& coverage,
                                                                       voxelGrid::VoxelIndex lower,
                                                                       std::stop_token cancellation = {});
} // namespace derivean::engine::terrainDetail
