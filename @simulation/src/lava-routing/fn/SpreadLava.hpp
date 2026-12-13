#pragma once

#include "lava-transport/schema/LavaPulse.hpp"
#include "world-terrain/schema/Terrain.hpp"

namespace derivean::simulation::planet {

// Route all the mass left after filling the channel. The last station
// accepts only thermally arrested rock, never a mobile boundary outflow.
[[nodiscard]] bool spreadLava(const world::Terrain& terrain, const world::TerrainRift& rift, LavaPulse& pulse,
                              double coolingDepthMeters);

} // namespace derivean::simulation::planet
