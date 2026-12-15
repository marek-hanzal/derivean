#pragma once
#include "refinement-flux/constant/RefinementFluxTolerance.hpp"
#include <limits>

namespace derivean::simulation::motion {
// Fraction of the measured exchange allowed in each work balance (docs/motion-balance.md).
inline constexpr double relativeWorkTolerance = 0.001;

namespace detail {
// S09's local conservation budget and a separate binary64 storage term. See docs/motion-balance.md.
inline constexpr double relativeBalanceTolerance = 1.0 / transfer::detail::relativeBalanceToleranceDenominator;
inline constexpr double storageTolerance = 32 * std::numeric_limits<double>::epsilon();
} // namespace detail
} // namespace derivean::simulation::motion
