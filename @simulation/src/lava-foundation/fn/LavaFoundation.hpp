#pragma once

#include "lava-foundation/schema/LavaFoundation.hpp"

namespace derivean::world {
struct Terrain;
struct WorldGrid;
} // namespace derivean::world

namespace derivean::simulation::planet {

struct FaultState;

// Fit against the indexed dimensions, before solving the smooth bed.
[[nodiscard]] bool projectLava(world::Terrain& terrain, const world::WorldGrid& grid, const FaultState& faults,
                               const LavaFoundation& foundation);

} // namespace derivean::simulation::planet
