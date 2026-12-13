#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {
using DirectedSegment = std::array<Vector3Double, 2>;

// Sign of (first cross second) dot displacement, with zero preserved for contact.
[[nodiscard]] int orientationSign(const DirectedSegment& first, const DirectedSegment& second,
                                  const DirectedSegment& displacement);
} // namespace derivean::world
