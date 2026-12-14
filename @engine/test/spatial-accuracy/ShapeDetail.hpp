#pragma once

#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::test::spatialAccuracy {
// Unit sphere at (0, 0, 0), component 1 at 1 kg/m^3, coverage [-1.25, 1.25] on each axis.
[[nodiscard]] world::MatterView makeShapeDetailSphere();
// S01 band: x in [0, 2], y in [0, 1], z in [0.1 + 0.25*x, 0.15 + 0.25*x]. Component 1.
[[nodiscard]] world::MatterView makeShapeDetailThinLayer(world::Vector3Double translationMeters = {},
                                                         double cellWidthMeters = 0.5);
// S01 layers: x and y in [0, 1], occupied z in [0, 0.25] and [0.75, 1].
// Both S01 controls use local coverage from (-1, -1, -1) to (3, 2, 2).
[[nodiscard]] world::MatterView makeShapeDetailGap(world::Vector3Double translationMeters = {},
                                                   double cellWidthMeters = 0.5);

[[nodiscard]] bool checkSpatialShapeDetail();
} // namespace derivean::engine::test::spatialAccuracy
