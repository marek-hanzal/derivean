#pragma once
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-grid/schema/VolumeContactScratch.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::voxelGrid {
// Ascending zero-based S01 points valid until the next call with this scratch.
// Empty means no positive volume or multiple components inside the voxel. Invalid inputs
// and allocation failures are errors. The caller checks the optical source separately.
[[nodiscard]] std::expected<std::span<const std::uint16_t>, std::string> connectedVolumePoints(
    const Geometry& geometry, const Voxel& voxel, VolumeContactScratch& scratch);
} // namespace derivean::engine::voxelGrid
