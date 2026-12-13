#pragma once
#include "interior/fn/ShellGeometry.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/FlowGrid.hpp"
#include "silicate-motion/fn/ReferenceProfile.hpp"
#include "world-body/fn/Surface.hpp"

namespace derivean::simulation::motion {

bool surfaceSide(const planet::PlanetMaterials& materials, Transport& transport, const FlowSide& side,
                 std::span<const ReferenceLayer> moving, double seconds);
bool moveSurface(planet::PlanetMaterials& materials, world::MaterialInventory& inventory, FlowCell& cell,
                 std::span<const ReferenceLayer> profile, std::size_t index, double seconds);
} // namespace derivean::simulation::motion
