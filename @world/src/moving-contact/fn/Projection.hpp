#pragma once
#include "material-geometry/fn/ExactVector.hpp"
#include "moving-contact/schema/ContactAxis.hpp"
#include <array>

namespace derivean::world::moving {
using Cubic = std::array<Integer, 4>;
// Bernstein coefficients multiplied by the same positive factor. See docs/motion-contact.md.
[[nodiscard]] Cubic projectedDistance(const CornerPaths& paths, ContactAxis axis, Edge offset);
[[nodiscard]] Cubic halfInterval(const Cubic& values, bool right);
[[nodiscard]] bool separatedThroughout(const CornerPaths& paths, bool knownTouch);
} // namespace derivean::world::moving
