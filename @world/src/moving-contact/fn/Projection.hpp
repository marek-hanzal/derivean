#pragma once
#include "material-geometry/fn/ExactVector.hpp"
#include "moving-contact/schema/ContactAxis.hpp"
#include <array>
#include <optional>

namespace derivean::world::moving {
// Along this axis both ends of a generating edge have the same projection.
[[nodiscard]] constexpr std::size_t representative(ContactAxis axis, std::size_t corner) {
    return corner == axis.first[1] ? axis.first[0] : (corner == axis.second[1] ? axis.second[0] : corner);
}

using Cubic = std::array<Integer, 4>;
// Bernstein coefficients multiplied by the same positive factor. See docs/motion-contact.md.
[[nodiscard]] Cubic projectedDistance(const CornerPaths& paths, ContactAxis axis, Edge offset);
[[nodiscard]] std::optional<boost::multiprecision::cpp_rational> grazingFraction(const Cubic& values);
[[nodiscard]] Cubic prefixInterval(const Cubic& values, const boost::multiprecision::cpp_rational& end);
[[nodiscard]] Cubic halfInterval(const Cubic& values, bool right);
[[nodiscard]] bool separatedThroughout(const CornerPaths& paths, bool knownTouch);
} // namespace derivean::world::moving
