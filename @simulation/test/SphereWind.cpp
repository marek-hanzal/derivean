#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereWind.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>

using namespace derivean;
using namespace derivean::sim;

namespace {

void require(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "SphereWind FAILED: %s\n", message);
    std::exit(1);
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12 * std::max(1.0, std::abs(expected));
}

SpherePlanet dryWorld() {
    SpherePlanet planet;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(4));
    const size_t n = size_t(planet.grid->cells);
    planet.elevation.assign(n, 100.0f);
    planet.basalt.assign(n, 0.0);
    planet.felsic.assign(n, 0.0);
    planet.sediment.assign(n, 0.0);
    planet.basaltSediment.assign(n, 0.0);
    planet.temperature.assign(n, 293.15f);
    planet.precipitation.assign(n, 0.0f);
    planet.solidLid.assign(n, 60'000.0f);
    planet.magmaShare.assign(n, 0.0f);
    planet.geotherm.assign(n, 0.03f);
    planet.digFloor.assign(n, 10'000.0f);
    planet.basement.assign(n, petrology::Basement::Oceanic);
    planet.macroGrad.resize(n);
    planet.oceanWet.assign(n, uint8_t(0));
    planet.marineCellM3.assign(n, 0.0);
    planet.freshwaterCellM3.assign(n, 0.0);
    planet.freshwaterLevel.assign(n, DryWaterLevel);
    planet.marinePoolLevel.assign(n, DryWaterLevel);
    planet.surfaceKelvin = 293.15;
    planet.mantle.omega = 7.292115e-5;
    planet.state.surfacePressurePa = 101325.0;
    planet.state.co2Bar = 0.0004;
    planet.state.oxygenBar = 0.21;
    planet.state.landFlora = 0.0;
    return planet;
}

double normalWind(const SpherePlanet& planet, int cell, unsigned slot) {
    const auto& grid = *planet.grid;
    const auto& face = grid.edges[size_t(grid.cellEdges[size_t(cell)][slot])];
    return dot(prevailingSphereWind(grid.centre[size_t(cell)], planet.mantle.omega), face.normal) *
           (face.left == cell ? 1.0 : -1.0);
}

} // namespace

void testSphereWind() {
    auto base = dryWorld();
    const auto& grid = *base.grid;
    const auto equator = std::ranges::min_element(grid.centre, {}, [](geometry::Vec3 u) { return std::abs(u.z); });
    const int donor = int(equator - grid.centre.begin());
    const double area = grid.area[size_t(donor)];
    base.sediment[size_t(donor)] = 2.0 * area;
    base.basaltSediment[size_t(donor)] = 1.0 * area;
    base.ledger.initialFelsic = base.sediment[size_t(donor)];
    base.ledger.initialBasalt = base.basaltSediment[size_t(donor)];

    // 1. Thin atmosphere below Shao & Lu fluid initiation threshold cannot move sand.
    auto calm = base;
    calm.state.surfacePressurePa = 1000.0;
    require(!transportSphereSand(calm, 1.0e6, true).moved &&
            calm.sediment == base.sediment && calm.basaltSediment == base.basaltSediment,
            "the same wind cannot start saltation in a thin atmosphere");

    // 2. Sustained rain holds the sand (aridity = 0).
    auto soaked = base;
    soaked.precipitation[size_t(donor)] = 2.5f;
    require(!transportSphereSand(soaked, 1.0e6, true).moved &&
            soaked.sediment == base.sediment && soaked.basaltSediment == base.basaltSediment,
            "sustained rain holds the sand");

    // 3. Freezing with snow cover holds the sand, while dry sub-zero ground still blows.
    auto snowy = base;
    snowy.temperature[size_t(donor)] = 260.0f;
    snowy.precipitation[size_t(donor)] = 0.05f;
    require(!transportSphereSand(snowy, 1.0e6, true).moved, "snow cover prevents aeolian deflation");
    auto coldDesert = base;
    coldDesert.temperature[size_t(donor)] = 260.0f;
    coldDesert.precipitation[size_t(donor)] = 0.0f;
    require(transportSphereSand(coldDesert, 1.0e6, true).moved, "dry sub-zero desert still allows saltation");

    // 4. Vegetation cover shields its footprint fraction even over long intervals.
    auto vegetation = base;
    vegetation.state.landFlora = 1.0;
    require(!transportSphereSand(vegetation, 1.0e6, true).moved, "full land flora shields the entire bed");
    vegetation.state.landFlora = 0.5;
    require(transportSphereSand(vegetation, 1.0e12, true).moved &&
            close(vegetation.sediment[size_t(donor)], 0.5 * base.sediment[size_t(donor)]) &&
            close(vegetation.basaltSediment[size_t(donor)], 0.5 * base.basaltSediment[size_t(donor)]),
            "a fixed vegetation footprint retains its share even over a long interval");

    // 5. Molten surface shields donor and blocks molten receivers.
    auto molten = base;
    molten.magmaShare[size_t(donor)] = 0.40f;
    require(!transportSphereSand(molten, 1.0e6, true).moved, "molten donor cannot saltate");

    // 6. Submerged lake/ocean bed cannot act as a donor, but can trap arriving sand.
    auto lakeBed = base;
    lakeBed.freshwaterLevel[size_t(donor)] = 150.0;
    require(!transportSphereSand(lakeBed, 1.0e6, true).moved, "submerged lake bed cannot donate sand");

    // 7. Dry interval updates atmospheric datum consistently.
    auto unpublished = base;
    auto published = base;
    unpublished.weatherDatumM = -5000.0;
    updateSphereAtmosphericDatum(published);
    require(transportSphereSand(unpublished, 1.0, false).moved &&
            transportSphereSand(published, 1.0, false).moved &&
            unpublished.weatherDatumM == published.weatherDatumM &&
            unpublished.sediment == published.sediment &&
            unpublished.basaltSediment == published.basaltSediment,
            "dry intervals publish a consistent hydrostatic datum");

    // 8. Downwind direction, exact rock conservation, and worker-count determinism.
    auto serial = base;
    require(transportSphereSand(serial, 1.0e4, true, nullptr).moved, "equatorial trade winds move dry sand");
    double felsicSum = 0.0, basaltSum = 0.0;
    bool downwindHit = false;
    for (unsigned k = 0; k < grid.degree[size_t(donor)]; ++k) {
        const int nb = grid.neighbors[size_t(donor)][k];
        if (normalWind(base, donor, k) > 0.0) {
            downwindHit |= serial.sediment[size_t(nb)] > 0.0 && serial.basaltSediment[size_t(nb)] > 0.0;
        } else {
            require(serial.sediment[size_t(nb)] == 0.0 && serial.basaltSediment[size_t(nb)] == 0.0,
                    "upwind neighbors receive zero sand");
        }
    }
    for (size_t i = 0; i < size_t(grid.cells); ++i) {
        felsicSum += serial.sediment[i];
        basaltSum += serial.basaltSediment[i];
    }
    require(downwindHit &&
            close(felsicSum, base.sediment[size_t(donor)]) &&
            close(basaltSum, base.basaltSediment[size_t(donor)]) &&
            budgetError(serial) < 1.0e-14,
            "wind moves sand strictly downwind while conserving felsic and basaltic sediment");

    // Worker-count determinism on a grid >= 4096 cells (L5 has 10242 cells).
    SpherePlanet big;
    big.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(5));
    const size_t bn = size_t(big.grid->cells);
    big.elevation.assign(bn, 100.0f);
    big.basalt.assign(bn, 0.0);
    big.felsic.assign(bn, 0.0);
    big.sediment.assign(bn, 0.0);
    big.basaltSediment.assign(bn, 0.0);
    big.temperature.assign(bn, 293.15f);
    big.precipitation.assign(bn, 0.0f);
    big.solidLid.assign(bn, 60'000.0f);
    big.magmaShare.assign(bn, 0.0f);
    big.oceanWet.assign(bn, uint8_t(0));
    big.marineCellM3.assign(bn, 0.0);
    big.freshwaterLevel.assign(bn, DryWaterLevel);
    big.marinePoolLevel.assign(bn, DryWaterLevel);
    big.surfaceKelvin = 293.15;
    big.mantle.omega = 7.292115e-5;
    big.state.surfacePressurePa = 101325.0;
    big.state.co2Bar = 0.0004;
    big.state.oxygenBar = 0.21;
    for (size_t i = 0; i < bn; i += 7) {
        big.sediment[i] = 1.5 * big.grid->area[i];
        big.basaltSediment[i] = 0.5 * big.grid->area[i];
    }
    auto bigSerial = big;
    auto bigParallel = big;
    core::Workers workers(4);
    require(transportSphereSand(bigSerial, 1.0e4, true, nullptr).moved &&
            transportSphereSand(bigParallel, 1.0e4, true, &workers).moved &&
            bigSerial.sediment == bigParallel.sediment &&
            bigSerial.basaltSediment == bigParallel.basaltSediment,
            "parallel and serial wind transport match bit-for-bit");

    std::printf("SphereWind PASSED\n");
}
