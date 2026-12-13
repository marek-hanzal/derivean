#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include <cstdint>
#include <vector>

namespace derivean::engine::execution {
struct Occurrence {
    std::uint32_t node;
    std::uint64_t area;
    simulation::interval::Interval interval;
    std::uint64_t group;
    std::uint64_t iteration;
    std::uint64_t generation;
    std::vector<simulation::interval::IntervalPosition> arrivals{};
};
} // namespace derivean::engine::execution
