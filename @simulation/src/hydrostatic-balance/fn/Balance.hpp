#pragma once
#include "hydrostatic-balance/schema/BalanceError.hpp"
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include "hydrostatic-balance/schema/OccupiedShell.hpp"
#include <cmath>
#include <expected>
#include <span>
#include <stop_token>

namespace derivean::simulation::hydrostatic {
// Equivalent-sphere monopole gravity on a coarse 4-shell mesh carries ~0.38 radial-shell lumping
// residual at inner interfaces plus angular discretization error (Step 4 replaces hydrostatic init).
[[nodiscard]] inline double coarseForceResidualLimit(unsigned surfaceRefinements) {
    return 0.42 + std::ldexp(0.25, -static_cast<int>(surfaceRefinements));
}

namespace balance {
// Both forces must describe the same discretization of each S01 volume, in field order.
[[nodiscard]] std::expected<BalanceDiagnostics, BalanceError> measureForces(
    const gravity::GravityView& field, std::span<const world::Vector3Double> gravityForcesNewtons,
    std::span<const world::Vector3Double> pressureForcesNewtons, std::span<const OccupiedShell> shells,
    double maximumRelativeForceResidual);
} // namespace balance

// Validated immutable S01 inventory and two columns in its point order. Supply only pressures
// recovered from this inventory. The balance calculation has no access to the radial solution.
[[nodiscard]] std::expected<HydrostaticBalance, BalanceError> assessHydrostaticBalance(
    const std::shared_ptr<const world::MaterialFields>& fields, std::span<const std::size_t> layerByPoint,
    std::span<const double> recoveredPressurePascals, double maximumRelativeForceResidual,
    std::stop_token cancellation = {});
} // namespace derivean::simulation::hydrostatic
