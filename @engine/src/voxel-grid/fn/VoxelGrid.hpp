#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-grid/schema/VoxelFace.hpp"
#include <optional>

namespace derivean::engine::voxelGrid {
using GeometryView = std::shared_ptr<const Geometry>;

// Index i owns [i / 8, (i + 1) / 8) along each axis in the planet frame.
[[nodiscard]] std::optional<VoxelIndex> voxelIndexAt(world::Vector3Double positionMeters);
[[nodiscard]] world::Vector3Double voxelCornerMeters(VoxelIndex index);
[[nodiscard]] bool containsVoxel(VoxelBox box, VoxelIndex index);
[[nodiscard]] constexpr bool hasFace(const Voxel& voxel, VoxelFace face) {
    return (voxel.exposedFaces & static_cast<std::uint8_t>(face)) != 0;
}

// A successful build has known occupancy throughout box. A null input is unavailable.
[[nodiscard]] std::expected<GeometryView, std::string> buildGeometry(const world::MatterView& matter, VoxelBox box);
[[nodiscard]] const Voxel* findVoxel(const Geometry& geometry, VoxelIndex index);
[[nodiscard]] std::span<const world::VolumeContribution> volumeContributions(const Geometry& geometry,
                                                                            const Voxel& voxel);
[[nodiscard]] std::span<const ExposedContribution> exposedContributions(const Geometry& geometry, const Voxel& voxel);
} // namespace derivean::engine::voxelGrid
