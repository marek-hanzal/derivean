#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetView {
struct Section {
    world::Vector3Double right;
    world::Vector3Double up;
    double angleRadians;
    double zoom = 1;
};
} // namespace derivean::engine::planetView
