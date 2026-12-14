#pragma once

#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::spatialAccuracy::remap {
[[nodiscard]] world::MatterView makeOverhang();
void checkOverhangReading(const world::MatterView& matter);
} // namespace derivean::engine::test::spatialAccuracy::remap
