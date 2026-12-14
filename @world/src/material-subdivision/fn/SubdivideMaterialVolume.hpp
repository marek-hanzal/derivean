#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-subdivision/schema/MaterialSubdivision.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<MaterialSubdivision, std::string> subdivideMaterialVolume(
    const MaterialVolume& parent, std::span<const MaterialFieldGradient> gradients);
} // namespace derivean::world
