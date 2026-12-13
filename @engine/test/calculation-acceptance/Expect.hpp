#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>
#include <string_view>

namespace derivean::engine::test {
inline void require(bool valid, std::string_view description) {
    if (!valid) {
        throw std::runtime_error(std::string(description));
    }
}

inline void compare(double actual, double expected, std::string_view quantity, double tolerance = 0) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} was {:.17g}, expected {:.17g} within {:.3g}", quantity, actual, expected, tolerance));
    }
}

inline void compareMatter(const world::MaterialFields& actual, const world::MaterialFields& expected) {
    require(actual.revision == expected.revision && actual.componentOffsets == expected.componentOffsets &&
                actual.components == expected.components &&
                actual.momentumKilogramMetersPerSecond == expected.momentumKilogramMetersPerSecond &&
                actual.internalEnergyJoules == expected.internalEnergyJoules &&
                std::ranges::equal(actual.extents, expected.extents,
                                   [](const auto& left, const auto& right) {
                                       return left.cornersMeters == right.cornersMeters;
                                   }),
            "different committed S01 data or revision on replay");
}
} // namespace derivean::engine::test
