#pragma once

#include "time/fn/ExactArithmetic.hpp"

namespace derivean::simulation::interval {

struct IntervalFraction {
    time::Unsigned128 numerator{0U, 0U};
    time::Unsigned128 denominator{1U, 0U};

    constexpr bool operator==(const IntervalFraction&) const noexcept = default;
};

// Exact dimensionless affine map from this frame to the sample root in [0, 1].
struct RootMapping {
    IntervalFraction begin{{0U, 0U}, {1U, 0U}};
    IntervalFraction width{{1U, 0U}, {1U, 0U}};
};

} // namespace derivean::simulation::interval
