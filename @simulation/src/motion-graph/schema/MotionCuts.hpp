#pragma once
#include "sample-time/schema/ExactSeconds.hpp"
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::simulation::motion {
// Pending material diagnostics follow nested parents. S03 also needs their exact graph occurrence.
template <class Failure> struct MotionCuts {
    std::size_t consecutive = 0;
    std::vector<std::pair<time::ExactSeconds, Failure>> unresolved;
};
} // namespace derivean::simulation::motion
