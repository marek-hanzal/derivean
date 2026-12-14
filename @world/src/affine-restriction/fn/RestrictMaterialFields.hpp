#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include <array>
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<std::array<MaterialPointInput, 2>, std::string> restrictMaterialFields(
    const MaterialFields& source, std::uint32_t owner, const std::array<MaterialVolume, 2>& children,
    const ExactMaterialFieldVector& angularMomentumOrigin, const ExactMaterialFieldNumber& relativeTolerance);
} // namespace derivean::world
