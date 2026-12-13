#pragma once
#include "material-geometry/schema/BoundaryPlane.hpp"
#include "material-geometry/schema/SectionInequality.hpp"
#include <array>

namespace derivean::world {
using DirectedSegment = std::array<Vector3Double, 2>;

// Sign of (first cross second) dot displacement, with zero preserved for contact.
[[nodiscard]] int orientationSign(const DirectedSegment& first, const DirectedSegment& second,
                                  const DirectedSegment& displacement);

[[nodiscard]] SectionInequality preciseSectionInequality(const BoundaryPlane& boundary, Vector3Double origin,
                                                         Vector3Double horizontal, Vector3Double vertical,
                                                         Vector3Double direction);
} // namespace derivean::world
