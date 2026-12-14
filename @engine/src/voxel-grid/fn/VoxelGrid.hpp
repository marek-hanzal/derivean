#pragma once
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-grid/schema/VoxelFace.hpp"
#include <expected>
#include <memory>
#include <optional>
#include <span>
#include <string>

namespace derivean::engine::voxelGrid {
using GeometryView = std::shared_ptr<const Geometry>;

// Index i owns [i / 8, (i + 1) / 8) along each axis in the planet frame.
[[nodiscard]] std::optional<VoxelIndex> voxelIndexAt(world::Vector3Double positionMeters);
// Corner conversion is exact for integer coordinates within ±2^53 voxels on every axis.
[[nodiscard]] world::Vector3Double voxelCornerMeters(VoxelIndex index);
[[nodiscard]] bool containsVoxel(VoxelBox box, VoxelIndex index);

[[nodiscard]] constexpr bool hasFace(const Voxel& voxel, VoxelFace face) {
    return (voxel.exposedFaces & static_cast<std::uint8_t>(face)) != 0;
}

// A successful build has known occupancy throughout box. A null input is unavailable.
[[nodiscard]] std::expected<GeometryView, std::string> buildGeometry(const world::MatterView& matter, VoxelBox box);
// A null result means no projected voxel. Use containsVoxel to distinguish outside coverage.
[[nodiscard]] const Voxel* findVoxel(const Geometry& geometry, VoxelIndex index);
// The supplied voxel must belong to this geometry.
[[nodiscard]] std::span<const world::VolumeContribution> volumeContributions(const Geometry& geometry,
                                                                             const Voxel& voxel);
[[nodiscard]] std::span<const ExposedContribution> exposedContributions(const Geometry& geometry, const Voxel& voxel);
} // namespace derivean::engine::voxelGrid
