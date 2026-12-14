#pragma once
#include "matter-sphere/schema/MatterSphereReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::world {
// Closed ball in planet-frame metres. Both lists are unique and ordered by point index in view.
[[nodiscard]] std::expected<MatterSphereReading, std::string> readMatterSphere(const MatterView& view,
                                                                               Vector3Double centerMeters,
                                                                               double radiusMeters);
} // namespace derivean::world
