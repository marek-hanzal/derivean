#pragma once
#include "interval/schema/Interval.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::simulation::motion {
// Only this motion proposal may be shortened again. Other nodes retain their own boundaries.
template <class Failure> struct MotionCuts {
    interval::Interval provisionalParent;
    std::size_t consecutive = 0;
    std::vector<std::pair<time::ExactSeconds, Failure>> unresolved;
};
} // namespace derivean::simulation::motion
