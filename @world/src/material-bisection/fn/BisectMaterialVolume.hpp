#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <array>
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<std::array<MaterialVolume, 2>, std::string> bisectMaterialVolume(
    const MaterialVolume& parent, const ExactMaterialFieldVector& inverseSquaredResolution);
} // namespace derivean::world
