#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <optional>

namespace derivean::engine::planetDiagnostics {
// The point index locates an owner in this revision only. The vector retains the direction of the maximum.
struct MotionMaximum {
    std::size_t point;
    world::Vector3Double vector;
    double magnitude;
    std::optional<std::size_t> corner{};
};
} // namespace derivean::engine::planetDiagnostics
