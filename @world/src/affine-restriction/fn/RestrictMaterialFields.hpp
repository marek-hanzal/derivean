#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
// Output has one slot per child in subdivision order.
[[nodiscard]] std::expected<void, std::string> restrictMaterialFields(
    const MaterialFields& source, std::uint32_t owner, std::span<const MaterialVolume> children,
    std::span<MaterialPointInput> output, const ExactMaterialFieldVector& angularMomentumOrigin,
    const ExactMaterialFieldNumber& relativeTolerance);
} // namespace derivean::world
