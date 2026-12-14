#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-thermal/schema/MaterialStates.hpp"
#include "spatial-thermal/schema/ThermalVolumeReading.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::spatialThermal {
// Integrate the verified S04 equilibria over each S09d intersection. A positive-volume
// intersection with a gradient in component mass or internal energy requires a separate integration law.
[[nodiscard]] std::expected<ThermalVolumeReading, std::string> readThermalVolume(const world::MatterView& view,
                                                                                 world::SpaceBox box,
                                                                                 const MaterialStates& material);
} // namespace derivean::simulation::spatialThermal
