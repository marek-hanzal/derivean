#pragma once
#include "matter-query/schema/PointReading.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <optional>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<PointReading, std::string> readPosition(const MatterView& view,
                                                                    Vector3Double positionMeters);
[[nodiscard]] std::expected<PointReading, std::string> readPosition(const MatterView& view,
                                                                    Vector3Double positionMeters,
                                                                    Vector3Double towardDirection);
[[nodiscard]] std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box);
[[nodiscard]] std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box,
                                                                   Vector3Double angularMomentumOriginMeters);
// Integrate and sum in exact arithmetic, including for uniform matter, then round the output.
[[nodiscard]] std::expected<VolumeReading, std::string> readAnalyticVolume(const MatterView& view, SpaceBox box);
[[nodiscard]] double totalMassKilograms(const VolumeReading& reading);
[[nodiscard]] double meanDensityKilogramsPerCubicMeter(const VolumeReading& reading);
[[nodiscard]] std::optional<double> occupiedMeanDensityKilogramsPerCubicMeter(const VolumeReading& reading);
[[nodiscard]] std::optional<double> massFraction(const VolumeReading& reading, std::uint32_t component);
[[nodiscard]] std::optional<Vector3Double> bulkVelocityMetersPerSecond(const VolumeReading& reading);
[[nodiscard]] SpaceBox planetBox(SpaceBox localBox, Vector3Double localOriginMeters);
} // namespace derivean::world
