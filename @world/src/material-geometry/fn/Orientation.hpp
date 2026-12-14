#pragma once
#include "material-geometry/schema/BoundaryPlane.hpp"
#include "material-geometry/schema/SectionInequality.hpp"
#include <array>
#include <span>

namespace derivean::world {
using DirectedSegment = std::array<Vector3Double, 2>;

// Sign of (first cross second) dot displacement, with zero preserved for contact.
[[nodiscard]] int orientationSign(const DirectedSegment& first, const DirectedSegment& second,
                                  const DirectedSegment& displacement);

[[nodiscard]] SectionInequality projectedEdge(const std::array<Vector3Double, 3>& face, std::size_t index,
                                              Vector3Double origin, Vector3Double horizontal, Vector3Double vertical,
                                              Vector3Double movement);
[[nodiscard]] bool withinContactBand(std::span<const Vector3Double> corners, Vector3Double origin,
                                     Vector3Double horizontal, Vector3Double vertical);
[[nodiscard]] SectionInequality preciseSectionInequality(const BoundaryPlane& boundary, Vector3Double origin,
                                                         Vector3Double horizontal, Vector3Double vertical,
                                                         Vector3Double direction);

// Coefficients for the three coordinate axes, oriented by the original opposite vertex.
[[nodiscard]] SectionInequality preciseCartesianInequality(const std::array<Vector3Double, 3>& face,
                                                           Vector3Double origin, int interiorOrientation);
} // namespace derivean::world
