#pragma once
#include "interval/schema/Interval.hpp"
#include "interval/schema/RootMapping.hpp"

namespace derivean::simulation::interval {
// Private to the implementation. Each selected part shares its immutable ancestry.
struct IntervalFrame {
    IntervalBounds bounds;
    RootMapping root;
};
} // namespace derivean::simulation::interval
