#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<MaterialFieldSample, std::string> sampleAffineMaterialField(
    const MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> gradients,
    const ExactMaterialFieldGeometry& geometry, const ExactMaterialFieldVector& positionMeters);
} // namespace derivean::world
