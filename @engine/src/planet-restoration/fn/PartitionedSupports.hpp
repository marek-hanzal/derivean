#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRestoration {
// Temporary support geometry for validation and recovery of the original spatial layout.
[[nodiscard]] std::expected<std::vector<world::MaterialVolume>, std::string> recoverSupports(
    const world::MaterialFields& fields, std::span<const std::size_t> layers, std::size_t initialPointCount);
} // namespace derivean::engine::planetRestoration
