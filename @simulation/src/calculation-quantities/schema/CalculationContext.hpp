#pragma once

#include "interval/schema/Interval.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>

namespace derivean::simulation::graph {

struct CalculationContext {
    std::uint64_t area;
    interval::Interval interval;
    time::PhysicalInterval physicalInterval;
    double requestedAccuracy;
};

} // namespace derivean::simulation::graph
