#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-volume/schema/VolumePartition.hpp"
#include "world-volume/schema/VolumeSample.hpp"

#include <optional>

namespace derivean::world {

[[nodiscard]] bool validAddress(const WorldGrid& grid, const VolumeAddress& address) noexcept;
[[nodiscard]] bool splitVolume(const WorldGrid& grid, VolumePartition& partition, const VolumeAddress& address,
                               Division division);
[[nodiscard]] std::optional<VolumeSample> sampleVolume(const WorldGrid& grid, const VolumePartition& partition,
                                                       Vector3Double direction, double depthMeters);
[[nodiscard]] double volumeCubicMeters(const WorldGrid& grid, const VolumeAddress& address);

[[nodiscard]] std::vector<double> sampleVolumeSlice(const WorldGrid& grid, double depthMeters);

} // namespace derivean::world
