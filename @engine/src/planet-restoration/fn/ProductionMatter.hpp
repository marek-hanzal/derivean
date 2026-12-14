#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRestoration {
[[nodiscard]] std::expected<void, std::string> checkProductionMatter(const world::MaterialFields& fields,
                                                                     std::span<const std::size_t> layers,
                                                                     std::size_t initialPointCount,
                                                                     double mixingAmplitude);
} // namespace derivean::engine::planetRestoration
