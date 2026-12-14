#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetView {
// Keep the axes at the start of a turn so a return to that angle restores the exact frame.
struct SectionRotation {
    world::Vector3Double direction;
    world::Vector3Double right;
    world::Vector3Double up;
    double angleRadians;
    bool atCenter;
};
} // namespace derivean::engine::planetView
