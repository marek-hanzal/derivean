#pragma once
#include "silicate-motion/fn/FlowGrid.hpp"
#include <span>

namespace derivean::simulation::motion {
bool advanceFlow(planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
                 std::span<const FlowSide> sides, double seconds);
}
