#pragma once

#include "../SpatialReadingFixtures.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <format>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy::remap {
inline constexpr double relativeTolerance = 1e-10;

inline void compareVector(world::Vector3Double actual, world::Vector3Double expected, world::Vector3Double tolerance,
                          std::string_view quantity) {
    fixtures::compare(actual.coordinateX, expected.coordinateX, tolerance.coordinateX, std::format("{} X", quantity));
    fixtures::compare(actual.coordinateY, expected.coordinateY, tolerance.coordinateY, std::format("{} Y", quantity));
    fixtures::compare(actual.coordinateZ, expected.coordinateZ, tolerance.coordinateZ, std::format("{} Z", quantity));
}
} // namespace derivean::engine::test::spatialAccuracy::remap
