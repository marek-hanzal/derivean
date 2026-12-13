#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>

namespace derivean::world::flux {

// A normalized, nonzero divisor and its one-word reciprocal from prepareProportion.
struct PreparedProportion {
    UnsignedCount normalizedDenominator;
    std::uint64_t reciprocal;
    unsigned shift;
};

} // namespace derivean::world::flux
