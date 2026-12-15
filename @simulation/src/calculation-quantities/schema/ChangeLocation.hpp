#pragma once

#include "interval/schema/IntervalPosition.hpp"

#include <cstdint>

namespace derivean::simulation::graph {

struct ChangeLocation {
    std::uint64_t area;
    interval::IntervalPosition position;
};

} // namespace derivean::simulation::graph
