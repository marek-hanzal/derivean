#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>

namespace derivean::world {
[[nodiscard]] std::expected<std::optional<ExactMaterialFieldNumber>, std::string_view> evaluateRangeQuantity(
    const MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> gradients,
    const ExactMaterialFieldGeometry& geometry, const ExactMaterialFieldVector& position, const RangeRequest& request);
} // namespace derivean::world
