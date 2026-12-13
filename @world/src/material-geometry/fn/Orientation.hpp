#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {
using DirectedSegment = std::array<Vector3Double, 2>;

// Sign of (first cross second) dot displacement, with zero preserved for contact.
[[nodiscard]] int orientationSign(const DirectedSegment& first, const DirectedSegment& second,
                                  const DirectedSegment& displacement);

// Section relative to a parallel face, measured along horizontal cross vertical.
[[nodiscard]] int parallelPlaneSeparation(const std::array<Vector3Double, 3>& face, Vector3Double origin,
                                          Vector3Double horizontal, Vector3Double vertical);
} // namespace derivean::world
