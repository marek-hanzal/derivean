#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<void, std::string> appendMaterialFieldGradients(
    MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> source);
} // namespace derivean::world
