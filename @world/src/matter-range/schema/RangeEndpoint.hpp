#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::world {
struct RangeEndpoint {
    double lower;
    double upper;
    std::uint32_t point;
    Vector3Double positionMeters;
};
} // namespace derivean::world
