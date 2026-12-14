#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::engine::planetInterval {
// Endpoints of the same S01 material corner. An interior corner can move farther than the surface.
struct CornerDisplacement {
    std::size_t point;
    std::size_t corner;
    world::Vector3Double startMeters;
    world::Vector3Double endMeters;
    double distanceMeters;
};
} // namespace derivean::engine::planetInterval
