#pragma once
#include "moving-contact/schema/AxisProjection.hpp"
#include "moving-contact/schema/ContactInstant.hpp"
#include <optional>
#include <utility>
#include <vector>

namespace derivean::world::moving {
// The axis separates at the lower end of the bracket. Its tight features locate the first touch.
[[nodiscard]] std::optional<ContactInstant> contactLocation(const CornerPaths& paths, const AxisProjection& projection,
                                                            int direction, double lower,
                                                            const boost::multiprecision::cpp_rational& upper);

// Pairs of surface sites along the event normal at sampleFraction. These are geometric candidates only.
// The impulse solver must check closure and spatial resolution separately for each pair.
[[nodiscard]] std::vector<std::pair<ExactPosition, ExactPosition>> projectedContactSites(const CornerPaths& paths,
                                                                                         const ContactInstant& instant);
} // namespace derivean::world::moving
