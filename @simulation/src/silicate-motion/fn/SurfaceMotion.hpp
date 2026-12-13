#pragma once
#include "interior/fn/ShellGeometry.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/FlowGrid.hpp"

namespace derivean::simulation::motion {

inline double surfaceHeight(const world::MaterialInventory& inventory, std::size_t index) {
    return inventory.surfaceDisplacementsMeters.empty() ? 0. : inventory.surfaceDisplacementsMeters.at(index);
}

inline double sampleRise(const interior::MantleShell& shell, double height) {
    return interior::radialCentroidMeters(shell.outerRadiusMeters + height, shell.innerRadiusMeters) -
           shell.sampleRadiusMeters;
}

bool surfaceSide(const planet::PlanetMaterials& materials, Transport& transport, const FlowSide& side, double seconds);
bool moveSurface(planet::PlanetMaterials& materials, world::MaterialInventory& inventory, FlowCell& cell,
                 std::size_t index, double seconds);
} // namespace derivean::simulation::motion
