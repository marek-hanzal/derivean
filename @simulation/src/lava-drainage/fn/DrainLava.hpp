#pragma once

#include "lava-foundation/schema/ChannelSupport.hpp"
#include "lava-transport/schema/LavaPulse.hpp"

namespace derivean::world {
struct Terrain;
struct TerrainRift;
} // namespace derivean::world

namespace derivean::simulation::planet {

// The opening is already fitted to this roofless rift. Only new floor and roof
// counts stay here. Drained mass is part of the remainder sent down the slope.
// A blocked path succeeds with no gap. Failure leaves both outputs untouched.
[[nodiscard]] bool drainLava(const world::Terrain& terrain, const world::TerrainRift& rift,
                             const world::LavaDeposit& opening, const ChannelSupport& support, LavaPulse& pulse,
                             double& gapVolumeCubicMeters);

} // namespace derivean::simulation::planet
