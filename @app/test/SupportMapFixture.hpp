#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/schema/PlanetState.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::application::test {

inline std::optional<simulation::planet::PlanetState> smallMapFixture() {
    using namespace simulation::planet;
    PlanetState planet;
    planet.grid = world::buildWorldGrid(10, referenceRadiiMeters, planetReferenceRadiusMeters);
    if (!planet.grid) {
        return std::nullopt;
    }
    planet.incidentSolarIrradianceWattsPerSquareMeter.resize(planet.grid->totalCellCount);
    auto inventory = makeInitialInventory(planet.grid, std::nullopt);
    auto profile = inventory ? deriveHydrostaticProfile(*inventory) : std::nullopt;
    if (!profile) {
        return std::nullopt;
    }
    planet.materials =
        std::make_shared<const PlanetMaterials>(std::make_shared<const world::MaterialInventory>(std::move(*inventory)),
                                                std::make_shared<const HydrostaticProfile>(std::move(*profile)));
    return planet;
}

// Cool only the top plane, with a small contrast between panels to exercise narrow display ranges.
inline simulation::planet::PlanetState cooledSupportFixture(simulation::planet::PlanetState planet) {
    auto materials = std::make_shared<simulation::planet::PlanetMaterials>(*planet.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    const auto& grid = *planet.grid;
    const auto panelCells = grid.panelWidth * grid.panelWidth;
    for (std::size_t cell = 0; cell < grid.totalCellCount; cell += panelCells) {
        const auto address = world::sampleVolume(grid, {}, grid.cellDirections.at(cell), 750.).value().address;
        for (auto& portion : world::writableBlock(*inventory, address).portions) {
            auto& energy = portion.balance.internalEnergy;
            energy /= 8;
            if (cell == 0) {
                energy -= energy / 100000;
            }
        }
    }
    materials->inventory = std::move(inventory);
    planet.materials = std::move(materials);
    return planet;
}

} // namespace derivean::application::test
