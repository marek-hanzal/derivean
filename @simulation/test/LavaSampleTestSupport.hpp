#pragma once

#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test::lavaSample {

inline constexpr std::array axes{world::Vector3Double{1., 0., 0.}, world::Vector3Double{0., 1., 0.},
                                 world::Vector3Double{0., 0., 1.}};
inline constexpr double densityKilogramsPerCubicMeter = 3000.;
inline constexpr double specificEnergyJoulesPerKilogram = 4096.;

inline world::MaterialInventory singleCellLava(int& failures, double radiusMeters,
                                               std::initializer_list<world::LavaLobe> lobes) {
    using namespace world;
    const auto grid = buildWorldGrid(
        3, std::array{radiusMeters - 200., radiusMeters - 100., radiusMeters, radiusMeters + 200.}, radiusMeters);
    if (!grid || lobes.size() == 0) {
        throw std::runtime_error("Lava sampling needs a grid and at least one lobe");
    }
    const auto sphere = buildTerrain(*grid, {}, {});
    if (!sphere || !sphere->rifts.empty() || !sphere->base.patches.empty()) {
        throw std::runtime_error("Build an undeformed sphere without rifts");
    }
    auto terrain = std::make_shared<Terrain>(*sphere);
    terrain->lava.lobes = lobes;
    const auto cell = locateSurfaceCell(*grid, terrain->lava.lobes.front().direction);
    double depositedVolumeCubicMeters = 0.;
    for (const auto& lobe : lobes) {
        depositedVolumeCubicMeters += lobe.volumeCubicMeters;
    }
    std::vector<double> volumes(grid->totalCellCount);
    if (cell >= grid->totalCellCount || !indexLava(terrain->lava, *grid, volumes) ||
        terrain->lava.maximumThicknessMeters.size() != grid->totalCellCount) {
        throw std::runtime_error("Index lava lobes and their cell bounds");
    }
    terrain->maximumHeightMeters = radialHeightMeters(radiusMeters, terrain->lava.maximumThicknessMeters[cell]);

    // The cell mean includes each deposit once over a flat reference sphere.
    requireSimulationNear(failures, "Full lava volume inside one cell", volumes[cell], depositedVolumeCubicMeters,
                          1.e-9 * depositedVolumeCubicMeters, "m^3");
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    inventory.terrain = terrain;
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.surfaceDisplacementsMeters[cell] =
        radialHeightMeters(radiusMeters, volumes[cell] / grid->cellAreasSquareMeters[cell]);
    const auto rock = columnAddress(*grid, grid->transitionIntervals + 1, cell);
    const auto exterior = columnAddress(*grid, grid->transitionIntervals + 2, cell);
    const double mass = densityKilogramsPerCubicMeter * (volumeCubicMeters(*grid, rock) + depositedVolumeCubicMeters);
    const auto balance = makeBalance(mass, mass * specificEnergyJoulesPerKilogram).value();
    const MaterialContribution stock{{"rock", 1}, {balance, 0, 0, rock}};
    if (!assignMaterial(inventory, rock, std::array{stock}) || !assignMaterial(inventory, exterior, {})) {
        throw std::runtime_error("Assign the upper stock with its lava and empty exterior");
    }
    return inventory;
}

} // namespace derivean::simulation::test::lavaSample
