#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::world {
[[nodiscard]] std::string_view volumeQueryError(
    const MatterView& view, SpaceBox box, std::optional<Vector3Double> angularMomentumOriginMeters = std::nullopt);

[[nodiscard]] std::expected<VolumeReading, std::string> integrateVolume(
    const MatterView& view, SpaceBox box, std::optional<Vector3Double> angularMomentumOriginMeters);
} // namespace derivean::world
