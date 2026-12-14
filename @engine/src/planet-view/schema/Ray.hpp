#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetView {
struct Ray {
    world::Vector3Double originMeters;
    world::Vector3Double direction;
};
} // namespace derivean::engine::planetView
