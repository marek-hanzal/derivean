#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace derivean::sim;

namespace {

void expect(bool pass, const char* message, double a = 0.0, double b = 0.0) {
    if (pass) return;
    std::fprintf(stderr, "SphereHydrology FAILED: %s (%.12g, %.12g)\n", message, a, b);
    std::exit(1);
}

void checkAge() {
    const auto early = evolveSpherePlanet(42, 4.5e9 - 1.0, 3);
    const auto boundary = evolveSpherePlanet(42, 4.5e9, 3);
    const auto late = evolveSpherePlanet(42, 4.5e9 + 1.0, 3);
    double worst = 0.0;
    for (size_t c = 0; c < early.elevation.size(); ++c) {
        const double height = boundary.elevation[c];
        worst = std::max({worst, std::abs(early.elevation[c] - height), std::abs(late.elevation[c] - height)});
    }
    expect(worst < 1.0, "one year at a previous pass boundary cannot rebuild the relief", worst);
}

void checkCondensation() {
    constexpr double YearSeconds = 365.2422 * 86400.0;
    auto world = makeSphereWorld(42, 39e6, 2, 12);
    const double initial = world.air.waterLedger.totalMassKg();
    const double previous = world.air.waterLedger.uncondensedMassKg;
    const bool stepped = advanceSphereWorld(world, world.instant.seconds + (31e6 + 0.5) * YearSeconds);
    const auto& water = world.air.waterLedger;
    const double liquid = world.planet.surfaceWater * 1000.0;
    expect(stepped && liquid > 1e19 && water.oceanMassKg + water.lakeMassKg > liquid * 0.999
               && std::abs(previous - water.uncondensedMassKg - liquid) / liquid < 1e-12,
           "live condensation debits the primordial stock and supplies liquid water",
           water.oceanMassKg + water.lakeMassKg, liquid);
    expect(std::abs(water.totalMassKg() - initial) / initial < 1e-12, "weather and condensation preserve the water inventory");
    const double ocean = water.oceanMassKg;
    syncSpectralAirSurface(world.air, world.planet);
    expect(water.oceanMassKg == ocean, "resync must preserve weather's ocean balance");
}

struct Basin {
    SpherePlanet planet;
    size_t ocean = 0, sill{}, floor{};

    Basin() {
        planet.grid = std::make_shared<const IcoGrid>(makeIcoGrid(1));
        const auto& g = *planet.grid;
        const auto adjacent = [&](size_t a, int32_t b) {
            const auto first = g.neighbors[a].begin(), last = first + g.degree[a];
            return std::find(first, last, b) != last;
        };
        sill = g.neighbors[ocean][0];
        for (int32_t c = 1; c < g.cells; ++c) {
            if (adjacent(sill, c) && !adjacent(ocean, c)) {
                floor = size_t(c);
                break;
            }
        }
        expect(floor != ocean, "fixture has a landlocked basin behind one saddle");
        const size_t n = size_t(g.cells);
        planet.elevation.assign(n, 100.0f);
        planet.elevation[ocean] = -10.0f;
        planet.elevation[sill] = 0.0f;
        planet.elevation[floor] = -5.0f;
        planet.surfaceWater = 9.0 * g.area[ocean];
        planet.felsic.resize(n);
        for (size_t c = 0; c < n; ++c) planet.felsic[c] = g.area[c] * (c == ocean ? 8000.0 : 10000.0);
        planet.basalt.assign(n, 0.0);
        planet.sediment.assign(n, 0.0);
        planet.precipitation.assign(n, 0.0f);
        planet.temperature.assign(n, 290.0f);
        solveSphereSeaLevel(planet);
    }
};

void checkBasin() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    expect(p.seaLevel > p.elevation[fixture.floor] && !p.oceanWet[fixture.floor], "fixture floor is below the ocean datum on dry land");
    erodeSphereSurface(p, 0.0);
    expect(p.riverDischarge[fixture.ocean] == 0.0 && p.freshwaterVolume == 0.0, "zero rain supplies no flow or lake");

    p.precipitation[fixture.floor] = 0.01f;
    erodeSphereSurface(p, 0.0);
    expect(p.riverDischarge[fixture.ocean] == 0.0 && p.freshwaterVolume == 0.0,
           "rain below evaporative demand cannot fill this lake terrace");

    p.precipitation[fixture.floor] = 2.0f;
    erodeSphereSurface(p, 0.0);
    const double volume = -p.elevation[fixture.floor] * g.area[fixture.floor];
    expect(p.riverDischarge[fixture.ocean] > 0.0 && p.freshwaterLevel[fixture.floor] == 0.0f
               && p.freshwaterVolume == volume, "rain below marine datum fills and spills the inland basin", p.freshwaterVolume, volume);
    solveSphereSeaLevel(p);
    double marine = 0.0;
    for (size_t c = 0; c < size_t(g.cells); ++c) {
        if (p.oceanWet[c]) marine += (p.seaLevel - p.elevation[c]) * g.area[c];
        marine += std::max(0.0, p.marinePoolLevel[c] - p.elevation[c]) * g.area[c];
    }
    expect(std::abs(marine + volume - p.surfaceWater) / p.surfaceWater < 1e-12, "freshwater storage is held out of the marine volume");
}

void checkRetainedStage() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    size_t shelf = fixture.floor;
    for (uint8_t i = 0; i < g.degree[fixture.floor]; ++i) {
        const size_t c = size_t(g.neighbors[fixture.floor][i]);
        if (c == fixture.sill) continue;
        const auto neighbors = g.neighbors[c].begin();
        if (std::find(neighbors, neighbors + g.degree[c], int32_t(fixture.ocean)) == neighbors + g.degree[c]) {
            shelf = c;
            break;
        }
    }
    expect(shelf != fixture.floor, "fixture has a second lake cell away from the ocean");
    p.elevation[shelf] = -2.0f;
    p.freshwaterLevel.assign(size_t(g.cells), float(DryWaterLevel));
    p.freshwaterLevel[fixture.floor] = p.freshwaterLevel[shelf] = 0.0f;
    p.surfaceWater = 0.8 * (5.0 * g.area[fixture.floor] + 2.0 * g.area[shelf]);
    solveSphereSeaLevel(p);
    const double expected = (p.surfaceWater - 5.0 * g.area[fixture.floor] - 2.0 * g.area[shelf])
                          / (g.area[fixture.floor] + g.area[shelf]);
    expect(p.freshwaterLevel[fixture.floor] == p.freshwaterLevel[shelf]
               && std::abs(p.freshwaterLevel[shelf] - expected) < 1e-6
               && p.freshwaterVolume <= p.surfaceWater,
           "if lake storage exceeds the stock, draw down its connected cells by a common stage",
           p.freshwaterLevel[shelf], expected);
}

void checkDryMarineSeed() {
    Basin fixture;
    auto& p = fixture.planet;
    const auto& g = *p.grid;
    p.elevation[fixture.sill] = -5.0f;
    p.elevation[fixture.floor] = -6.0f;
    p.freshwaterLevel.assign(size_t(g.cells), float(DryWaterLevel));
    p.freshwaterLevel[fixture.floor] = -5.0f;
    p.surfaceWater = 2.0 * g.area[fixture.ocean] + g.area[fixture.floor];
    p.felsic[fixture.floor] = 8000 * g.area[fixture.floor];
    for (int i = 0; i < 2; ++i) {
        solveSphereSeaLevel(p);
        expect(std::abs(p.seaLevel + 8.0) < 1e-12 && p.freshwaterLevel[fixture.floor] == -5.0f
                   && !p.oceanWet[fixture.floor] && p.freshwaterVolume == g.area[fixture.floor],
               "Oceanic crust above the marine head must retain rainwater behind its actual sill",
               p.seaLevel, p.freshwaterLevel[fixture.floor]);
    }
    p.elevation[fixture.floor] = -20.0f;
    p.freshwaterLevel[fixture.floor] = -18.0f;
    p.surfaceWater = 2.0 * g.area[fixture.floor];
    solveSphereSeaLevel(p);
    expect(p.seaLevel == DryWaterLevel && p.freshwaterLevel[fixture.floor] == -18.0f
               && p.freshwaterVolume == p.surfaceWater,
           "A lake holding all the liquid stock must stay fresh even on eligible crust");

    p.elevation[fixture.sill] = -7.0f;
    p.elevation[fixture.floor] = -8.0f;
    p.felsic[fixture.floor] = 10000 * g.area[fixture.floor];
    p.freshwaterLevel[fixture.ocean] = -9.0f;
    p.freshwaterLevel[fixture.floor] = -5.0f;
    p.surfaceWater = 1.5 * g.area[fixture.ocean] + 3.0 * g.area[fixture.floor];
    solveSphereSeaLevel(p);
    const double settled = p.seaLevel;
    expect(settled > -7.0 && p.oceanWet[fixture.floor] && p.freshwaterVolume == 0.0,
           "An admitting marine seed must release water from the next lake in the same solve", settled);
    solveSphereSeaLevel(p);
    expect(std::abs(p.seaLevel - settled) < 1e-12,
           "Repeating the sea solve must preserve the newly connected stage", p.seaLevel, settled);
}

void checkSediment() {
    const double pass = sedimentPassage(0.001, 110000.0);
    const double half = sedimentPassage(0.001, 55000.0);
    expect(std::abs(pass - half * half) < 1e-15, "attenuation is invariant under subdividing a uniform reach", pass, half * half);
    expect(std::abs(sedimentVolume(1.0, 1.0) * 2550.0 - 5825.0) < 1e-10, "bulk sediment volume follows source mass");

    Basin fixture;
    auto& p = fixture.planet;
    const size_t src = fixture.sill;
    const double source = 10000.0 * p.grid->area[src];
    p.felsic[src] = 0.0;
    p.basalt[src] = source;
    p.ledger.initialBasalt = source;
    p.precipitation[src] = 2.0f;
    erodeSphereSurface(p, 1e5);
    expect(p.basalt[src] < source && p.basaltSediment[src] > 0.0 && budgetError(p) < 1e-12,
           "bare basalt can erode and stays in the basalt inventory after deposition", p.basalt[src], source);
}

void checkDeepLake() {
    auto p = evolveSpherePlanet(42, 0.0, 1);
    p.surfaceWater = 1e16;
    const Vec3 centre = p.grid->centre[0];
    const double ground = sampleSphereTerrain(p, centre).ground;
    p.freshwaterLevel[0] = float(ground + 150.0);
    const auto sample = sampleSphereTerrain(p, centre);
    expect(sample.freshwaterLevel - sample.ground > 100.0, "deep standing water reaches the playable terrain query");
}

} // namespace

void testSphereHydrology() {
    checkAge();
    checkCondensation();
    checkBasin();
    checkRetainedStage();
    checkDryMarineSeed();
    checkSediment();
    checkDeepLake();
}
