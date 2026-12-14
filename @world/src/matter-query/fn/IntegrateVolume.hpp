#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<VolumeReading, std::string> integrateVolume(
    const MatterView& view, SpaceBox box, std::optional<Vector3Double> angularMomentumOriginMeters);
} // namespace derivean::world
