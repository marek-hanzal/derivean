#pragma once
#include "moving-contact/schema/AxisProjection.hpp"
#include <algorithm>
#include <span>
#include <vector>

namespace derivean::world::moving {
[[nodiscard]] inline std::vector<AxisProjection> subdivideProjections(std::span<const AxisProjection> projections,
                                                                      bool right) {
    std::vector<AxisProjection> child;
    child.reserve(projections.size());
    for (const auto& projection : projections) {
        // Two opposite strict signs rule out this axis throughout the open interval.
        int direction = 0;
        bool impossible = false;
        for (const auto& entry : projection.distances) {
            const auto& values = entry.second;
            if (values.front() == 0 || values.back() == 0) {
                continue;
            }
            const int sign = values.front().sign();
            if (std::ranges::none_of(values, [&](const Integer& value) {
                    return value.sign() == -sign;
                })) {
                if (direction == -sign) {
                    impossible = true;
                    break;
                }
                direction = sign;
            }
        }
        if (impossible) {
            continue;
        }
        auto& part = child.emplace_back(projection.axis, decltype(AxisProjection::distances){});
        part.distances.reserve(projection.distances.size());
        for (const auto& [edge, values] : projection.distances) {
            part.distances.emplace_back(edge, halfInterval(values, right));
        }
    }
    return child;
}
} // namespace derivean::world::moving
