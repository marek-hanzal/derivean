#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>

namespace derivean::render {
struct SurfaceTriangle {
    std::uint32_t point;
    std::array<world::Vector3Double, 3> cornersMeters;
    world::Vector3Double outward;
};
} // namespace derivean::render
