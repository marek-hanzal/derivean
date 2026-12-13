#pragma once
#include "interval/schema/LocalCoordinate.hpp"
#include <memory>

namespace derivean::simulation::interval {
struct IntervalFrame;
using Interval = std::shared_ptr<const IntervalFrame>;

// Original, unreduced boundaries in the parent. The root has no parent.
struct IntervalBounds {
    std::uint64_t rootIdentity;
    Interval parent;
    LocalCoordinate begin;
    LocalCoordinate end;
};
} // namespace derivean::simulation::interval
