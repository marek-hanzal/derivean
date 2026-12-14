#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include <array>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<std::array<MaterialVolume, 2>, std::string> bisectMaterialVolume(
    const MaterialVolume& parent, std::span<const MaterialFieldGradient> gradients = {});
} // namespace derivean::world
