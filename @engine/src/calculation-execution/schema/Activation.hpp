#pragma once
#include "interval/schema/Interval.hpp"
#include <cstdint>
#include <string>

namespace derivean::engine::execution {
// A group instantiates the plan over one interacting set of areas. Empty subgraph selects the entire plan.
struct Activation {
    std::uint64_t group;
    std::string subgraph;
    std::uint64_t area;
    simulation::interval::Interval interval;
    bool sleeping = false;
};
} // namespace derivean::engine::execution
