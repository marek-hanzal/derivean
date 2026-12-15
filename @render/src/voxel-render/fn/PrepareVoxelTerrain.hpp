#pragma once
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRun {
class MaterialColumn;
}

namespace derivean::render {
enum class VoxelBinding { appearance, flight };

// Supply complete regions of one immutable matter view and its committed S04 column.
// Keep the result across camera and lighting changes until the geometry or material identity changes.
[[nodiscard]] std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareVoxelTerrain(
    std::span<const engine::voxelGrid::GeometryView> regions, const engine::planetRun::MaterialColumn& material,
    VoxelBinding binding = VoxelBinding::appearance);
// This read-only rendering path uses S04 recovered from the same fields with uniform component and internal
// energy densities. The fields may carry affine momentum.
[[nodiscard]] std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareVoxelTerrain(
    std::span<const engine::voxelGrid::GeometryView> regions, const simulation::thermal::ThermodynamicView& material);
} // namespace derivean::render
