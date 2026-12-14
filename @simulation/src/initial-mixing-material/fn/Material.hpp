#pragma once
#include "initial-mixing-exchange/schema/Inventory.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::initialMixing {
// The source states and inventories follow the same stable point order as the material fields.
[[nodiscard]] std::expected<std::vector<Inventory>, std::string> inventories(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states);

[[nodiscard]] std::expected<void, std::string> verify(const world::MaterialFields& before,
                                                      const world::MaterialFields& after);
} // namespace derivean::simulation::initialMixing
