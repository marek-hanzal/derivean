#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereCoast.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>

using namespace derivean;
using namespace derivean::sim;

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

} // namespace

void testSphereCoast() {
    SpherePlanet original;
    original.grid = std::make_shared<grid::IcoGrid>(grid::makeIcoGrid(5));
    const auto& grid = *original.grid;
    const int sea = grid::locateCell(grid, {1.0, 0.0, 0.0});
    original.mantle.omega = 7.292115e-5;
    original.seaLevel = 0.0;
    original.surfaceKelvin = 290.0;
    original.salinity = 35.0;
    original.elevation.assign(grid.cells, 50.0f);
    original.elevation[sea] = -100.0f;
    original.surfaceWater = 100.0 * grid.area[sea];
    original.oceanWet.assign(grid.cells, 0);
    original.oceanWet[sea] = 1;
    original.magmaShare.assign(grid.cells, 0.0f);
    original.sediment.assign(grid.cells, 0.0);
    original.basaltSediment.assign(grid.cells, 0.0);
    original.felsic.assign(grid.cells, 0.0);
    original.basalt.assign(grid.cells, 0.0);
    original.alteredCrust.resize(grid.cells);

    const geometry::Vec3 wind = prevailingSphereWind(grid.centre[sea], original.mantle.omega);
    int windward = grid.neighbors[sea][0], leeward = windward;
    for (int k = 0; k < grid.degree[sea]; ++k) {
        const int j = grid.neighbors[sea][k];
        if (dot(wind, grid.centre[j]) > dot(wind, grid.centre[windward])) windward = j;
        if (dot(wind, grid.centre[j]) < dot(wind, grid.centre[leeward])) leeward = j;
        original.basalt[j] = 500.0 * grid.area[j];
    }
    original.sediment[windward] = 0.002 * grid.area[windward];
    original.ledger.boundWater = original.alteredCrust[windward].shallowWater = 0.05 * grid.area[windward];
    constexpr double Years = 10e6;

    auto open = original;
    erodeSphereCoasts(open, Years);
    expect(open.basalt[windward] < original.basalt[windward], "onshore wind cuts the exposed basalt");
    expect(open.basalt[leeward] == original.basalt[leeward], "offshore wind leaves the lee shore");
    expect(open.sediment[sea] > 0.0 && open.basaltSediment[sea] > 0.0, "the local basin receives both sediment sources");
    expect(close(sum(open.basalt) + sum(open.basaltSediment), sum(original.basalt)) &&
           close(sum(open.sediment), sum(original.sediment)), "each lithology is conserved");
    expect(open.ledger.boundWater < original.ledger.boundWater && open.surfaceWater > original.surfaceWater &&
           close(open.ledger.boundWater + open.surfaceWater, original.ledger.boundWater + original.surfaceWater),
           "cutting hydrated rock returns its water to the surface");

    core::Workers workers(4);
    auto threaded = original;
    erodeSphereCoasts(threaded, Years, &workers);
    expect(threaded.basalt == open.basalt && threaded.basaltSediment == open.basaltSediment &&
           threaded.sediment == open.sediment && threaded.surfaceWater == open.surfaceWater,
           "fixed commit order gives the same worker result");

    auto retained = original;
    retained.oceanWet[sea] = 0;
    retained.seaLevel = DryWaterLevel;
    retained.marinePoolLevel.assign(grid.cells, DryWaterLevel);
    retained.marinePoolLevel[sea] = 0.0;
    erodeSphereCoasts(retained, Years);
    expect(retained.basalt == open.basalt && retained.basaltSediment == open.basaltSediment,
           "retained seawater uses its own shoreline");

    auto ice = original;
    ice.surfaceKelvin = 238.0;
    erodeSphereCoasts(ice, Years);
    expect(ice.ledger.eroded == 0.0, "continuous sea ice blocks local wave growth");
    auto shoal = original;
    shoal.elevation[sea] = -1.0f;
    erodeSphereCoasts(shoal, Years);
    expect(shoal.basalt == original.basalt && shoal.sediment[sea] > 0.0,
           "waves over the shoal can rework loose cover without cutting the underlying rock");
    auto lava = original;
    lava.magmaticCrust.resize(grid.cells);
    lava.magmaticCrust[windward].lava.volume = 75.0 * grid.area[windward];
    erodeSphereCoasts(lava, Years);
    expect(lava.basalt[windward] == original.basalt[windward] &&
           lava.sediment[windward] == original.sediment[windward] &&
           lava.magmaticCrust[windward].lava.volume == 75.0 * grid.area[windward],
           "only emergent solid relief can contribute sediment");

    // Semigroup / step-size invariance: 4 substeps of dt/4 at fixed geometry cut the same
    // bedrock volume as 1 step of dt (equilibrium shore-platform sheltering does not reset).
    {
        auto oneShort = original;
        oneShort.sediment[windward] = 0.0;
        oneShort.basalt[windward] = 5000.0 * grid.area[windward];
        auto fourShort = oneShort;
        erodeSphereCoasts(oneShort, 1.0e6);
        for (int s = 0; s < 4; ++s) erodeSphereCoasts(fourShort, 0.25e6);
        const double c1 = 5000.0 * grid.area[windward] - oneShort.basalt[windward];
        const double c4 = 5000.0 * grid.area[windward] - fourShort.basalt[windward];
        expect(c1 > 0.0 && std::abs(c4 - c1) / c1 < 0.02,
               "subdividing coastal erosion into four substeps matches a single step without platform-reset bias");
        expect(close(oneShort.ledger.eroded, sum(oneShort.basaltSediment)),
               "coastal ledger.eroded records actual cut rock volume");
    }

    // W4-C2: Leeward coast facing an open multi-cell ocean still erodes soft cover via ocean swell.
    {
        auto wide = original;
        for (int i = 0; i < grid.cells; ++i) {
            if (grid.centre[i].x > 0.7 && i != leeward) {
                wide.oceanWet[i] = 1;
                wide.elevation[i] = -2000.0f;
            }
        }
        wide.oceanWet[leeward] = 0;
        wide.elevation[leeward] = 50.0f;
        wide.sediment[leeward] = 20.0 * grid.area[leeward];
        const double before = wide.sediment[leeward];
        erodeSphereCoasts(wide, 1.0e6);
        expect(wide.sediment[leeward] < before,
               "leeward coast facing a wide open ocean erodes loose cover via distant storm swell");
    }
}
