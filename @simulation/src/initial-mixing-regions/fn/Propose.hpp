#pragma once
#include "initial-mixing-exchange/schema/Inventory.hpp"
#include "initial-mixing-exchange/schema/Request.hpp"
#include "initial-mixing-regions/schema/Settings.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::initialMixing {
[[nodiscard]] std::expected<std::vector<Request>, std::string> propose(const world::MaterialFields& fields,
                                                                       std::span<const Inventory> inventories,
                                                                       Settings settings);
} // namespace derivean::simulation::initialMixing
