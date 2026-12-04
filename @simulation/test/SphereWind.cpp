#include "planet/fn/SurfaceContext.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/Climate.hpp"
#include "aeolian/fn/AeolianWind.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "SphereWind FAILED: %s\n", message);
    std::exit(1);
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12 * std::max(1.0, std::abs(expected));
}

planet::Planet dryWorld() {
    planet::Planet planet;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(4));
    const size_t n = size_t(planet.grid->cells);
    planet.topography.elevation.assign(n, 100.0f);
    planet.crust.basalt.assign(n, 0.0);
    planet.crust.felsic.assign(n, 0.0);
    planet.crust.sediment.assign(n, 0.0);
    planet.crust.basaltSediment.assign(n, 0.0);
    planet.climate.temperature.assign(n, 293.15f);
    planet.climate.precipitation.assign(n, 0.0f);
    planet.lid.solidLid.assign(n, 60'000.0f);
    planet.crust.magmaShare.assign(n, 0.0f);
    planet.crust.geotherm.assign(n, 0.03f);
    planet.crust.digFloor.assign(n, 10'000.0f);
    planet.crust.basement.assign(n, petrology::Basement::Oceanic);
    planet.topography.macroGrad.resize(n);
    planet.ocean.oceanWet.assign(n, uint8_t(0));
    planet.ocean.marineCellM3.assign(n, 0.0);
    planet.hydrology.freshwaterCellM3.assign(n, 0.0);
    planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    planet.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    planet.climate.surfaceKelvin = 293.15;
    planet.mantle.omega = 7.292115e-5;
    planet.state.surfacePressurePa = 101325.0;
    planet.state.co2Bar = 0.0004;
    planet.state.oxygenBar = 0.21;
    planet.state.landFlora = 0.0;
    return planet;
}

double normalWind(const planet::Planet& planet, int cell, unsigned slot) {
    const auto& grid = *planet.grid;
    const auto& face = grid.edges[size_t(grid.cellEdges[size_t(cell)][slot])];
    return dot(ocean::prevailingWind(grid.centre[size_t(cell)], planet.mantle.omega), face.normal) *
           (face.left == cell ? 1.0 : -1.0);
}

} // namespace

void testSphereWind() {
    auto base = dryWorld();
    const auto& grid = *base.grid;
    const auto equator = std::ranges::min_element(grid.centre, {}, [](geometry::Vec3 u) { return std::abs(u.z); });
    const int donor = int(equator - grid.centre.begin());
    const double area = grid.area[size_t(donor)];
    base.crust.sediment[size_t(donor)] = 2.0 * area;
    base.crust.basaltSediment[size_t(donor)] = 1.0 * area;
    base.ledger.initialFelsic = base.crust.sediment[size_t(donor)];
    base.ledger.initialBasalt = base.crust.basaltSediment[size_t(donor)];

    // 1. Thin atmosphere below Shao & Lu fluid initiation threshold cannot move sand.
    auto calm = base;
    calm.state.surfacePressurePa = 1000.0;
    require(!planet::transportPlanetSand(calm, 1.0e6, true).moved &&
            calm.crust.sediment == base.crust.sediment && calm.crust.basaltSediment == base.crust.basaltSediment,
            "the same wind cannot start saltation in a thin atmosphere");

    // 2. Sustained rain holds the sand (aridity = 0).
    auto soaked = base;
    soaked.climate.precipitation[size_t(donor)] = 2.5f;
    require(!planet::transportPlanetSand(soaked, 1.0e6, true).moved &&
            soaked.crust.sediment == base.crust.sediment && soaked.crust.basaltSediment == base.crust.basaltSediment,
            "sustained rain holds the sand");

    // 3. Freezing with snow cover holds the sand, while dry sub-zero ground still blows.
    auto snowy = base;
    snowy.climate.temperature[size_t(donor)] = 260.0f;
    snowy.climate.precipitation[size_t(donor)] = 0.05f;
    require(!planet::transportPlanetSand(snowy, 1.0e6, true).moved, "snow cover prevents aeolian deflation");
    auto coldDesert = base;
    coldDesert.climate.temperature[size_t(donor)] = 260.0f;
    coldDesert.climate.precipitation[size_t(donor)] = 0.0f;
    require(planet::transportPlanetSand(coldDesert, 1.0e6, true).moved, "dry sub-zero desert still allows saltation");

    // 4. Vegetation cover shields its footprint fraction even over long intervals.
    auto vegetation = base;
    vegetation.state.landFlora = 1.0;
    require(!planet::transportPlanetSand(vegetation, 1.0e6, true).moved, "full land flora shields the entire bed");
    vegetation.state.landFlora = 0.5;
    require(planet::transportPlanetSand(vegetation, 1.0e12, true).moved &&
            close(vegetation.crust.sediment[size_t(donor)], 0.5 * base.crust.sediment[size_t(donor)]) &&
            close(vegetation.crust.basaltSediment[size_t(donor)], 0.5 * base.crust.basaltSediment[size_t(donor)]),
            "a fixed vegetation footprint retains its share even over a long interval");

    // 5. Molten surface shields donor and blocks molten receivers.
    auto molten = base;
    molten.crust.magmaShare[size_t(donor)] = 0.40f;
    require(!planet::transportPlanetSand(molten, 1.0e6, true).moved, "molten donor cannot saltate");

    // 6. Submerged lake/ocean bed cannot act as a donor, but can trap arriving sand.
    auto lakeBed = base;
    lakeBed.hydrology.freshwaterLevel[size_t(donor)] = 150.0;
    require(!planet::transportPlanetSand(lakeBed, 1.0e6, true).moved, "submerged lake bed cannot donate sand");

    // 7. Dry interval updates atmospheric datum consistently.
    auto unpublished = base;
    auto published = base;
    unpublished.climate.weatherDatumM = -5000.0;
    [&]() { auto _c = planet::planetClimateContext(published); return weather::updateAtmosphericDatum(_c); }();
    require(planet::transportPlanetSand(unpublished, 1.0, false).moved &&
            planet::transportPlanetSand(published, 1.0, false).moved &&
            unpublished.climate.weatherDatumM == published.climate.weatherDatumM &&
            unpublished.crust.sediment == published.crust.sediment &&
            unpublished.crust.basaltSediment == published.crust.basaltSediment,
            "dry intervals publish a consistent hydrostatic datum");

    // 8. Downwind direction, exact rock conservation, and worker-count determinism.
    auto serial = base;
    require(planet::transportPlanetSand(serial, 1.0e4, true, nullptr).moved, "equatorial trade winds move dry sand");
    double felsicSum = 0.0, basaltSum = 0.0;
    bool downwindHit = false;
    for (unsigned k = 0; k < grid.degree[size_t(donor)]; ++k) {
        const int nb = grid.neighbors[size_t(donor)][k];
        if (normalWind(base, donor, k) > 0.0) {
            downwindHit |= serial.crust.sediment[size_t(nb)] > 0.0 && serial.crust.basaltSediment[size_t(nb)] > 0.0;
        } else {
            require(serial.crust.sediment[size_t(nb)] == 0.0 && serial.crust.basaltSediment[size_t(nb)] == 0.0,
                    "upwind neighbors receive zero sand");
        }
    }
    for (size_t i = 0; i < size_t(grid.cells); ++i) {
        felsicSum += serial.crust.sediment[i];
        basaltSum += serial.crust.basaltSediment[i];
    }
    require(downwindHit &&
            close(felsicSum, base.crust.sediment[size_t(donor)]) &&
            close(basaltSum, base.crust.basaltSediment[size_t(donor)]) &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(serial)) < 1.0e-14,
            "wind moves sand strictly downwind while conserving felsic and basaltic sediment");

    // Worker-count determinism on a grid >= 4096 cells (L5 has 10242 cells).
    planet::Planet big;
    big.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(5));
    const size_t bn = size_t(big.grid->cells);
    big.topography.elevation.assign(bn, 100.0f);
    big.crust.basalt.assign(bn, 0.0);
    big.crust.felsic.assign(bn, 0.0);
    big.crust.sediment.assign(bn, 0.0);
    big.crust.basaltSediment.assign(bn, 0.0);
    big.climate.temperature.assign(bn, 293.15f);
    big.climate.precipitation.assign(bn, 0.0f);
    big.lid.solidLid.assign(bn, 60'000.0f);
    big.crust.magmaShare.assign(bn, 0.0f);
    big.ocean.oceanWet.assign(bn, uint8_t(0));
    big.ocean.marineCellM3.assign(bn, 0.0);
    big.hydrology.freshwaterLevel.assign(bn, ocean::DryWaterLevel);
    big.ocean.marinePoolLevel.assign(bn, ocean::DryWaterLevel);
    big.climate.surfaceKelvin = 293.15;
    big.mantle.omega = 7.292115e-5;
    big.state.surfacePressurePa = 101325.0;
    big.state.co2Bar = 0.0004;
    big.state.oxygenBar = 0.21;
    for (size_t i = 0; i < bn; i += 7) {
        big.crust.sediment[i] = 1.5 * big.grid->area[i];
        big.crust.basaltSediment[i] = 0.5 * big.grid->area[i];
    }
    auto bigSerial = big;
    auto bigParallel = big;
    core::Workers workers(4);
    require(planet::transportPlanetSand(bigSerial, 1.0e4, true, nullptr).moved &&
            planet::transportPlanetSand(bigParallel, 1.0e4, true, &workers).moved &&
            bigSerial.crust.sediment == bigParallel.crust.sediment &&
            bigSerial.crust.basaltSediment == bigParallel.crust.basaltSediment,
            "parallel and serial wind transport match bit-for-bit");

    std::printf("SphereWind PASSED\n");
}
