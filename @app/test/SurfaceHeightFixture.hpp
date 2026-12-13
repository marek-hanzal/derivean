#pragma once

#include "planet/schema/PlanetState.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::application::test {

// Geometry controls only. Change the interface while keeping the stock and velocity fixtures fixed.
inline simulation::planet::PlanetState surfaceHeightFixture(simulation::planet::PlanetState planet, double height) {
    auto materials = std::make_shared<simulation::planet::PlanetMaterials>(*planet.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    auto& offsets = inventory->surfaceDisplacementsMeters;
    offsets.resize(planet.grid->totalCellCount);
    for (std::size_t cell = 0; cell < offsets.size(); ++cell) {
        offsets[cell] = cell % 2 == 0 ? height : -height;
    }
    materials->inventory = std::move(inventory);
    planet.materials = std::move(materials);
    return planet;
}

} // namespace derivean::application::test
