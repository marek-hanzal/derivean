#pragma once
#include "hydrostatic-balance/schema/BalanceError.hpp"
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include <expected>
#include <span>
#include <stop_token>

namespace derivean::simulation::hydrostatic {
// Validated immutable S01 inventory and two columns in its point order. Supply only pressures
// recovered from this inventory. The balance calculation has no access to the radial solution.
[[nodiscard]] std::expected<HydrostaticBalance, BalanceError> assessHydrostaticBalance(
    const std::shared_ptr<const world::MaterialFields>& fields, std::span<const std::size_t> layerByPoint,
    std::span<const double> recoveredPressurePascals, double maximumRelativeForceResidual,
    std::stop_token cancellation = {});
} // namespace derivean::simulation::hydrostatic
