#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "motion-balance-integral/schema/OwnerMotion.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::motion::detail {
[[nodiscard]] bool validMotionColumns(const world::MaterialFields& fields);
[[nodiscard]] std::expected<OwnerMotion, std::string> measureOwnerMotion(const world::MaterialFields& fields,
                                                                         std::uint32_t point);
} // namespace derivean::simulation::motion::detail
