#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::engine::planetDiagnostics {
// The point index locates an owner in this revision only. The vector retains the direction of the maximum.
struct MotionMaximum {
    std::size_t point;
    world::Vector3Double vector;
    double magnitude;
};
} // namespace derivean::engine::planetDiagnostics
