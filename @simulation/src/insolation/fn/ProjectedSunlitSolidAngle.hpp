#pragma once

#include "math/schema/Vector3Double.hpp"

#include <span>

namespace derivean::simulation::insolation {

// Integral of max(0, normal · sunDirectionUnit) over a convex unit-sphere polygon.
// Corners follow the outward, counterclockwise winding along minor great-circle arcs.
[[nodiscard]] double projectedSunlitSolidAngle(std::span<const math::Vector3Double> corners,
                                               const math::Vector3Double& sunDirectionUnit) noexcept;

} // namespace derivean::simulation::insolation
