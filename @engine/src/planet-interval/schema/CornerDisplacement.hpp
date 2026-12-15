#pragma once
#include "vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::engine::planetInterval {
// Endpoints of the same S01 material corner. An interior corner can move farther than the surface.
struct CornerDisplacement {
    std::size_t point;
    std::size_t corner;
    core::Vector3Double startMeters;
    core::Vector3Double endMeters;
    double distanceMeters;
};
} // namespace derivean::engine::planetInterval
