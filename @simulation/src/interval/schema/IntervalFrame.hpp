#pragma once
#include "interval/schema/Interval.hpp"
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::simulation::interval {
// Private to the implementation. Each selected part shares its immutable ancestry.
struct IntervalFrame {
    IntervalBounds bounds;
    boost::multiprecision::cpp_rational rootBegin;
    boost::multiprecision::cpp_rational rootWidth;
};
} // namespace derivean::simulation::interval
