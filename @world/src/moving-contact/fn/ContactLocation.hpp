#pragma once
#include "moving-contact/schema/AxisProjection.hpp"
#include "moving-contact/schema/ContactInstant.hpp"
#include <optional>

namespace derivean::world::moving {
// The axis separates at the lower end of the bracket. Its tight features locate the first touch.
[[nodiscard]] std::optional<ContactInstant> contactLocation(const CornerPaths& paths, const AxisProjection& projection,
                                                            int direction, double lower,
                                                            const boost::multiprecision::cpp_rational& upper);
} // namespace derivean::world::moving
