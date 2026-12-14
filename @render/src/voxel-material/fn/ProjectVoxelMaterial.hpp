#pragma once
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include "voxel-material/schema/VoxelMaterial.hpp"
#include <optional>

namespace derivean::engine::planetRun {
class MaterialColumn;
}

namespace derivean::engine::voxelGrid {
struct Geometry;
struct Voxel;
} // namespace derivean::engine::voxelGrid

namespace derivean::render {
// Resolve once per voxel using the whole exposed boundary and readings from the same fields.
// An empty result means there is no exposed matter to project.
[[nodiscard]] std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const simulation::thermal::ThermodynamicView& readings);

// The live planet already carries the validated S04 column. Read it without copying.
[[nodiscard]] std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const engine::planetRun::MaterialColumn& readings);
} // namespace derivean::render
