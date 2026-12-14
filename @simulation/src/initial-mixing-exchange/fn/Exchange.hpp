#pragma once
#include "initial-mixing-exchange/schema/Allocation.hpp"
#include "initial-mixing-exchange/schema/Inventory.hpp"
#include "initial-mixing-exchange/schema/Request.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::initialMixing {
// Stable material point order in and out. Specific energies belong only to the initial state.
[[nodiscard]] std::expected<std::vector<Allocation>, std::string> exchange(std::span<const Inventory> inventories,
                                                                           std::span<const Request> requests);
} // namespace derivean::simulation::initialMixing
