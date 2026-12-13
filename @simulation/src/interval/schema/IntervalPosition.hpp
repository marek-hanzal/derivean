#pragma once
#include "interval/schema/Interval.hpp"

namespace derivean::simulation::interval {
struct IntervalPosition {
    Interval interval;
    LocalCoordinate coordinate;
};
} // namespace derivean::simulation::interval
