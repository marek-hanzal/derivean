#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"
#include <cstdint>

namespace derivean::world {
// Signed parameter along the input direction. Denominators are strictly positive.
struct RayLimit {
    Integer numerator;
    Integer denominator;
    std::uint32_t point;
};
} // namespace derivean::world
