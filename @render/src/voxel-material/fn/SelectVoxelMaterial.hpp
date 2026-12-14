#pragma once
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "voxel-grid/schema/ExposedContribution.hpp"
#include "voxel-material/schema/VoxelMaterialSource.hpp"
#include <expected>
#include <optional>
#include <span>
#include <string>

namespace derivean::render {
[[nodiscard]] std::expected<std::optional<VoxelMaterialSource>, std::string> selectVoxelMaterial(
    std::span<const engine::voxelGrid::ExposedContribution> exposures,
    std::span<const simulation::thermodynamics::ThermodynamicState> states);
} // namespace derivean::render
