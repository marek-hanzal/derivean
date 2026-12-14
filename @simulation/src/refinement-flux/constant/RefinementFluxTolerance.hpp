#pragma once
#include <cstdint>

namespace derivean::simulation::transfer::detail {
// Check balances in the prescribed 10^-10 budget without rounding the tolerance itself.
inline constexpr std::uint64_t relativeBalanceToleranceDenominator = 10000000000ULL;
} // namespace derivean::simulation::transfer::detail
