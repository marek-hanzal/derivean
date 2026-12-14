#pragma once

#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::engine::test::spatialAccuracy::adaptive {
inline constexpr world::Vector3Double laneOriginMeters{64, -32, 16};
inline constexpr std::uint32_t firstComponent = 1;
inline constexpr std::uint32_t secondComponent = 2;
inline constexpr double corridorEndMeters = 3;
inline constexpr double detachedStartMeters = 3.25;
inline constexpr double laneEndMeters = 4.25;

[[nodiscard]] world::SpaceBox laneBox(double firstMeters, double lastMeters);
[[nodiscard]] world::MatterView makeLane();
void compareLaneInventory(const world::MatterView& matter);
void compareMatterBits(const world::MatterView& actual, const world::MatterView& expected);
} // namespace derivean::engine::test::spatialAccuracy::adaptive
