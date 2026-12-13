#pragma once
#include "matter-query/schema/PointReading.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
[[nodiscard]] std::expected<PointReading, std::string> readPosition(const MatterView& view,
                                                                    Vector3Double positionMeters);
[[nodiscard]] std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box);
[[nodiscard]] double totalMassKilograms(const VolumeReading& reading);
[[nodiscard]] double meanDensityKilogramsPerCubicMeter(const VolumeReading& reading);
[[nodiscard]] SpaceBox planetBox(SpaceBox localBox, Vector3Double localOriginMeters);
} // namespace derivean::world
