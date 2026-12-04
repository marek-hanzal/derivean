#include "coast/fn/CoastErosion.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Ocean.hpp"
#include "planet/type/Planet.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>

using namespace derivean;
using namespace derivean;

namespace {

void expect(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "SphereCoast FAILED: %s\n", message);
    std::exit(1);
}

double sum(const std::vector<double>& stock) {
    return std::accumulate(stock.begin(), stock.end(), 0.0);
}

bool close(double a, double b) {
    return std::abs(a - b) <= 1.0e-12 * std::max(std::abs(a), std::abs(b));
}

void runCoast(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr) {
    coast::erodeCoasts({*planet.grid, planet.topography.elevation, planet.ocean,
                        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
                         planet.hydrology.freshwaterVolume},
                        planet.crust, planet.tectonics.damage, planet.climate.temperature,
                        planet.climate.surfaceKelvin, planet.mantle.omega,
                        planet.ledger.boundWater, planet.ledger.eroded, planet.ledger.deposited},
                       dtYears, workers);
}

} // namespace

void testSphereCoast() {
    planet::Planet original;
    original.grid = std::make_shared<grid::IcoGrid>(grid::makeIcoGrid(5));
    const auto& grid = *original.grid;
    const int sea = grid::locateCell(grid, {1.0, 0.0, 0.0});
    original.mantle.omega = 7.292115e-5;
    original.ocean.seaLevel = 0.0;
    original.climate.surfaceKelvin = 290.0;
    original.ocean.salinity = 35.0;
    original.topography.elevation.assign(grid.cells, 50.0f);
    original.topography.elevation[sea] = -100.0f;
    original.ocean.surfaceWater = 100.0 * grid.area[sea];
    original.ocean.oceanWet.assign(grid.cells, 0);
    original.ocean.oceanWet[sea] = 1;
    original.crust.magmaShare.assign(grid.cells, 0.0f);
    original.crust.sediment.assign(grid.cells, 0.0);
    original.crust.basaltSediment.assign(grid.cells, 0.0);
    original.crust.felsic.assign(grid.cells, 0.0);
    original.crust.basalt.assign(grid.cells, 0.0);
    original.crust.alteredCrust.resize(grid.cells);

    const geometry::Vec3 wind = ocean::prevailingWind(grid.centre[sea], original.mantle.omega);
    int windward = grid.neighbors[sea][0], leeward = windward;
    for (int k = 0; k < grid.degree[sea]; ++k) {
        const int j = grid.neighbors[sea][k];
        if (dot(wind, grid.centre[j]) > dot(wind, grid.centre[windward])) windward = j;
        if (dot(wind, grid.centre[j]) < dot(wind, grid.centre[leeward])) leeward = j;
        original.crust.basalt[j] = 500.0 * grid.area[j];
    }
    original.crust.sediment[windward] = 0.002 * grid.area[windward];
    original.ledger.boundWater = original.crust.alteredCrust[windward].shallowWater = 0.05 * grid.area[windward];
    constexpr double Years = 10e6;

    auto open = original;
    runCoast(open, Years);
    expect(open.crust.basalt[windward] < original.crust.basalt[windward], "onshore wind cuts the exposed basalt");
    expect(open.crust.basalt[leeward] == original.crust.basalt[leeward], "offshore wind leaves the lee shore");
    expect(open.crust.sediment[sea] > 0.0 && open.crust.basaltSediment[sea] > 0.0, "the local basin receives both sediment sources");
    expect(close(sum(open.crust.basalt) + sum(open.crust.basaltSediment), sum(original.crust.basalt)) &&
           close(sum(open.crust.sediment), sum(original.crust.sediment)), "each lithology is conserved");
    expect(open.ledger.boundWater < original.ledger.boundWater && open.ocean.surfaceWater > original.ocean.surfaceWater &&
           close(open.ledger.boundWater + open.ocean.surfaceWater, original.ledger.boundWater + original.ocean.surfaceWater),
           "cutting hydrated rock returns its water to the surface");

    core::Workers workers(4);
    auto threaded = original;
    runCoast(threaded, Years, &workers);
    expect(threaded.crust.basalt == open.crust.basalt && threaded.crust.basaltSediment == open.crust.basaltSediment &&
           threaded.crust.sediment == open.crust.sediment && threaded.ocean.surfaceWater == open.ocean.surfaceWater,
           "fixed commit order gives the same worker result");

    auto retained = original;
    retained.ocean.oceanWet[sea] = 0;
    retained.ocean.seaLevel = ocean::DryWaterLevel;
    retained.ocean.marinePoolLevel.assign(grid.cells, ocean::DryWaterLevel);
    retained.ocean.marinePoolLevel[sea] = 0.0;
    runCoast(retained, Years);
    expect(retained.crust.basalt == open.crust.basalt && retained.crust.basaltSediment == open.crust.basaltSediment,
           "retained seawater uses its own shoreline");

    auto ice = original;
    ice.climate.surfaceKelvin = 238.0;
    runCoast(ice, Years);
    expect(ice.ledger.eroded == 0.0, "continuous sea ice blocks local wave growth");
    auto shoal = original;
    shoal.topography.elevation[sea] = -1.0f;
    runCoast(shoal, Years);
    expect(shoal.crust.basalt == original.crust.basalt && shoal.crust.sediment[sea] > 0.0,
           "waves over the shoal can rework loose cover without cutting the underlying rock");
    auto lava = original;
    lava.crust.magmaticCrust.resize(grid.cells);
    lava.crust.magmaticCrust[windward].lava.volume = 75.0 * grid.area[windward];
    runCoast(lava, Years);
    expect(lava.crust.basalt[windward] == original.crust.basalt[windward] &&
           lava.crust.sediment[windward] == original.crust.sediment[windward] &&
           lava.crust.magmaticCrust[windward].lava.volume == 75.0 * grid.area[windward],
           "only emergent solid relief can contribute sediment");

    // Semigroup / step-size invariance: 4 substeps of dt/4 at fixed geometry cut the same
    // bedrock volume as 1 step of dt (equilibrium shore-platform sheltering does not reset).
    {
        auto oneShort = original;
        oneShort.crust.sediment[windward] = 0.0;
        oneShort.crust.basalt[windward] = 5000.0 * grid.area[windward];
        auto fourShort = oneShort;
        runCoast(oneShort, 1.0e6);
        for (int s = 0; s < 4; ++s) runCoast(fourShort, 0.25e6);
        const double c1 = 5000.0 * grid.area[windward] - oneShort.crust.basalt[windward];
        const double c4 = 5000.0 * grid.area[windward] - fourShort.crust.basalt[windward];
        expect(c1 > 0.0 && std::abs(c4 - c1) / c1 < 0.02,
               "subdividing coastal erosion into four substeps matches a single step without platform-reset bias");
        expect(close(oneShort.ledger.eroded, sum(oneShort.crust.basaltSediment)),
               "coastal ledger.eroded records actual cut rock volume");
    }

    // W4-C2: Leeward coast facing an open multi-cell ocean still erodes soft cover via ocean swell.
    {
        auto wide = original;
        for (int i = 0; i < grid.cells; ++i) {
            if (grid.centre[i].x > 0.7 && i != leeward) {
                wide.ocean.oceanWet[i] = 1;
                wide.topography.elevation[i] = -2000.0f;
            }
        }
        wide.ocean.oceanWet[leeward] = 0;
        wide.topography.elevation[leeward] = 50.0f;
        wide.crust.sediment[leeward] = 20.0 * grid.area[leeward];
        const double before = wide.crust.sediment[leeward];
        runCoast(wide, 1.0e6);
        expect(wide.crust.sediment[leeward] < before,
               "leeward coast facing a wide open ocean erodes loose cover via distant storm swell");
    }
}
