#pragma once

#include "lava-transport/schema/LavaPulse.hpp"
#include "magma-transport/schema/MagmaPath.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "world-terrain/schema/TerrainRift.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Return the thickness the two thermal fronts can arrest during supply.
[[nodiscard]] std::optional<double> supplyLava(const MagmaPath& path, const world::TerrainRift& rift,
                                               const MantleNetwork& network, double conductivityWattsPerMeterKelvin,
                                               LavaPulse& pulse);

} // namespace derivean::simulation::planet
