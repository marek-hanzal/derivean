// Cohesive spectral atmosphere, moisture conservation, and lava-plume weather suite (297 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "geometry/constant/Sphere.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "weather/fn/WeatherTransport.hpp"
#include "weather/fn/WeatherWater.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <numeric>

using namespace derivean;
using namespace derivean::planet;

namespace {

void expect(bool condition, const char* message, double value = 0.0) {
    if (condition) return;
    std::fprintf(stderr, "SphereWeather FAILED: %s (%.12g)\n", message, value);
    std::exit(1);
}

void fill(std::vector<double>& values, double value) {
    std::fill(values.begin(), values.end(), value);
}

void isolateAir(weather::SpectralAir& air) {
    air.storms.clear();
    for (auto* field : {&air.moisture, &air.soilMoisture, &air.surfaceWater, &air.snowpack, &air.eastWind,
                        &air.northWind, &air.stream, &air.cloudCover, &air.orography, &air.magma,
                        &air.lakeCover, &air.lakeWaterKg}) fill(*field, 0.0);
    fill(air.temperature, 288.0);
    fill(air.landMask, 1.0);
}

void checkPoles(const World& world) {
    auto air = world.air;
    // Give the polar wind a nearby storm too, so the base wind and vortex projection
    // must both converge in the physical ECEF frame.
    weather::StormCell storm{};
    storm.kind = weather::StormKind::Extratropical;
    storm.center = normalized(geometry::Vec3{0.043, 0.0, 1.0});
    storm.intensity = 0.8;
    storm.radiusMax = 300000.0;
    storm.radiusOuter = 1800000.0;
    storm.maxWind = 28.0;
    storm.coreDropPa = 3500.0;
    air.storms.push_back(storm);
    constexpr double metre = 1.0 / geometry::PlanetRadius;
    for (const double hemisphere : {-1.0, 1.0}) {
        const auto pole = weather::sampleSpectralAir(air, {0.0, 0.0, hemisphere}, 0.0);
        for (const geometry::Vec3 dir : {geometry::Vec3{metre, 0.0, hemisphere}, geometry::Vec3{0.0, metre, hemisphere},
                              geometry::Vec3{-metre, 0.0, hemisphere}, geometry::Vec3{0.0, -metre, hemisphere}}) {
            const auto near = weather::sampleSpectralAir(air, dir, 0.0);
            expect(std::abs(near.temperature - pole.temperature) < 1e-3, "polar temperatures converge toward one point",
                   near.temperature - pole.temperature);
            expect(std::abs(near.humidity - pole.humidity) < 1e-4, "polar humidity converges toward one point",
                   near.humidity - pole.humidity);
            expect(length(near.wind - pole.wind) < 1e-3, "physical polar wind including storms is continuous",
                   length(near.wind - pole.wind));
        }
    }
}

void checkSignedAltitude(const World& world) {
    const geometry::Vec3 u{1.0, 0.0, 0.0};
    const double datum = weather::weatherDatum(world.planet.climate);
    terrain::TerrainColumn col{};
    col.seaLevel = datum;
    col.ground = datum - 500.0;
    col.oceanConnected = false;
    const geometry::Vec3 feet = u * (geometry::PlanetRadius + col.ground);
    const auto dry = sampleWorld(world, feet, nullptr, &col);
    const auto expected = weather::sampleSpectralAir(world.air, u, -500.0);
    expect(std::abs(dry.pressure - expected.pressure) < 1e-5 && dry.pressure > dry.seaLevelPressure,
           "dry land below sea level uses signed pressure altitude", dry.pressure);
    expect(std::abs(dry.temperature - expected.temperature) < 1e-6, "dry land below sea level uses signed lapse",
           dry.temperature - expected.temperature);
    col.oceanConnected = true;
    const auto ocean = sampleWorld(world, feet, nullptr, &col);
    expect(ocean.pressure == ocean.seaLevelPressure, "underwater air is sampled at the ocean surface");
    col.oceanConnected = false;
    col.freshwaterLevel = datum - 300.0;
    const auto lake = sampleWorld(world, feet, nullptr, &col);
    expect(std::abs(lake.pressure - weather::sampleSpectralAir(world.air, u, -300.0).pressure) < 1e-5,
           "underwater air is sampled at the lake surface", lake.pressure);
}

void checkOrographicAdvection(const World& world) {
    auto planet = world.planet;
    planet.ocean.surfaceWater = 0.0;
    auto still = world.air;
    isolateAir(still);
    const int nLon = still.basis.nLon;
    const size_t ridge = size_t(nLon / 2);
    for (int j = 0; j < still.basis.nLat; ++j) {
        const size_t cell = size_t(j) * size_t(nLon) + ridge;
        still.orography[cell] = 3000.0;
        still.temperature[cell] -= weather::WeatherLapseRate * still.orography[cell];
    }
    auto moving = still;
    fill(moving.eastWind, 20.0);
    weather::stepSpectralAir(still, planet::planetSpectralAirContext(planet), world.instant, 900.0);
    weather::stepSpectralAir(moving, planet::planetSpectralAirContext(planet), world.instant, 900.0);
    const size_t cell = size_t(still.basis.nLat / 2) * size_t(nLon) + ridge;
    const double delta = moving.temperature[cell] - still.temperature[cell];
    expect(std::abs(delta) < 1e-10, "horizontal advection leaves a uniform reference temperature over a ridge", delta);
}

void checkLakeExchange(const World& world) {
    auto planet = world.planet;
    std::fill(planet.ocean.oceanWet.begin(), planet.ocean.oceanWet.end(), 0);
    std::fill(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(), float(ocean::DryWaterLevel));
    std::fill(planet.ocean.marinePoolLevel.begin(), planet.ocean.marinePoolLevel.end(), ocean::DryWaterLevel);
    const size_t lake = 0;
    planet.hydrology.freshwaterLevel[lake] = planet.topography.elevation[lake] + 50.0f;
    planet.hydrology.freshwaterVolume = 50.0 * planet.grid->area[lake];
    planet.hydrology.freshwaterCellM3.assign(size_t(planet.grid->cells), 0.0);
    planet.hydrology.freshwaterCellM3[lake] = planet.hydrology.freshwaterVolume;
    auto air = weather::makeSpectralAir(planet::planetSpectralAirContext(planet), 42);
    const auto cover = std::max_element(air.lakeCover.begin(), air.lakeCover.end());
    const size_t idx = size_t(cover - air.lakeCover.begin());
    expect(*cover == 1.0, "single lake covers the selected weather cell in this fixture", *cover);
    const double oldLake = air.lakeWaterKg[idx];
    expect(std::abs(air.waterLedger.lakeMassKg / (1000.0 * planet.hydrology.freshwaterVolume) - 1.0) < 1e-12,
           "lake projection preserves the volume from geology");

    air.storms.clear();
    for (auto* field : {&air.moisture, &air.soilMoisture, &air.surfaceWater, &air.snowpack,
                        &air.eastWind, &air.northWind, &air.stream}) fill(*field, 0.0);
    fill(air.temperature, 288.0);
    air.waterLedger.vapourMassKg = air.waterLedger.soilMassKg = air.waterLedger.snowpackMassKg = 0.0;
    air.waterLedger.surfaceMassKg = 0.0;
    auto rainy = air;
    const double area = air.basis.weight[idx / size_t(air.basis.nLon)]
        * (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius / air.basis.nLon);
    rainy.moisture[idx] = 30.0;
    rainy.waterLedger.vapourMassKg = rainy.moisture[idx] * area;
    const double rainBudget = rainy.waterLedger.totalMassKg();
    weather::stepSpectralAir(rainy, planet::planetSpectralAirContext(planet), world.instant, 900.0);
    const double rain = rainy.precipitation[idx] * 1000.0 * 900.0 * area;
    expect(rain > 0.0 && std::abs((rainy.lakeWaterKg[idx] - oldLake) / rain - 1.0) < 1e-9 && rainy.soilMoisture[idx] == 0.0,
           "precipitation over the lake fills its water instead of the soil", rain);
    expect(std::abs(rainy.waterLedger.totalMassKg() / rainBudget - 1.0) < 1e-13, "rain conserves the closed water inventory");

    const double dryBudget = air.waterLedger.totalMassKg();
    weather::stepSpectralAir(air, planet::planetSpectralAirContext(planet), world.instant, 900.0);
    expect(air.lakeWaterKg[idx] < oldLake && air.moisture[idx] > 0.0 && air.precipitation[idx] == 0.0,
           "lake evaporation supplies its own air cell", air.moisture[idx]);
    expect(std::abs(air.waterLedger.totalMassKg() / dryBudget - 1.0) < 1e-13,
           "lake evaporation conserves the closed water inventory");
    const auto stored = rainy.lakeWaterKg;
    weather::syncSpectralAirSurface(rainy, planet::planetSpectralAirContext(planet));
    expect(rainy.lakeWaterKg == stored, "resync at the same lake geometry preserves weather transfers");
    planet.hydrology.freshwaterLevel[lake] = float(ocean::DryWaterLevel);
    planet.hydrology.freshwaterVolume = 0.0;
    planet.hydrology.freshwaterCellM3[lake] = 0.0;
    weather::syncSpectralAirSurface(rainy, planet::planetSpectralAirContext(planet));
    expect(rainy.waterLedger.lakeMassKg == 0.0 && std::abs(rainy.waterLedger.totalMassKg() / rainBudget - 1.0) < 1e-13,
           "a disappearing lake returns its remaining water to the liquid inventory");
}

void checkGeologicalLakeRelease() {
    weather::SpectralAir air;
    air.landMask.assign(2, 1.0);
    air.condensedReferenceKg = air.waterLedger.oceanMassKg = 1000.0;
    weather::syncWeatherLakes(air, {{1.0, 0.0}, {1000.0, 0.0}});
    expect(air.waterLedger.oceanMassKg == 0.0, "all condensed water starts in a lake");

    const weather::GeologicalWaterTargets targets{60.0, 800.0};
    weather::syncWeatherLakes(air, {{1.0, 1.0}, {500.0, 300.0}}, targets);
    const auto& water = air.waterLedger;
    expect(water.oceanMassKg == 0.0 && water.lakeMassKg == 800.0 &&
           water.interiorMassKg == 60.0 && water.uncondensedMassKg == 140.0 &&
           air.lakeWaterKg[0] == 500.0 && air.lakeWaterKg[1] == 300.0 &&
           air.condensedReferenceKg == 800.0 && water.totalMassKg() == 1000.0,
           "the same sync supplies steam, rock and lake expansion from the receding lake");
}

void checkDeferredLakeFill() {
    weather::SpectralAir air;
    air.landMask.assign(1, 1.0);
    air.condensedReferenceKg = 1000.0;
    air.waterLedger.oceanMassKg = 800.0;
    air.waterLedger.soilMassKg = 200.0;
    const weather::GeologicalWaterTargets targets{0.0, 1000.0};
    weather::syncWeatherLakes(air, {{1.0}, {1000.0}}, targets);
    expect(air.lakeTargetKg[0] == 800.0 && air.lakeWaterKg[0] == 800.0, "lake target records the funded amount");
    air.waterLedger.soilMassKg = 0.0;
    air.waterLedger.oceanMassKg = 200.0;
    weather::syncWeatherLakes(air, {{1.0}, {1000.0}}, targets);
    expect(air.lakeTargetKg[0] == 1000.0 && air.lakeWaterKg[0] == 1000.0 &&
           air.waterLedger.oceanMassKg == 0.0 && air.waterLedger.totalMassKg() == 1000.0,
           "an unchanged lake target can receive its unfunded balance once water returns");
}

void checkLocalTransport() {
    weather::SpectralAir air;
    air.basis = spectral::makeSpectralBasis(42);
    const auto& b = air.basis;
    const size_t nLon = size_t(b.nLon), cells = size_t(b.nLat) * nLon;
    air.moisture.assign(cells, 0.5);
    air.stream.resize(cells);
    for (size_t i = 0; i < cells; ++i) {
        const double lon = 2.0 * std::numbers::pi * (i % nLon) / nLon;
        air.stream[i] = -30.0 * geometry::PlanetRadius * b.cosLat[i / nLon] * std::cos(lon);
    }
    const auto uniform = weather::transportVapour(air, 7200.0);
    for (double q : uniform) expect(std::abs(q - 0.5) < 1e-12, "divergence-free polar transport maintains a uniform tracer", q);
    const size_t source = nLon + nLon / 4;
    air.moisture[source] += 1.0;
    const auto transported = weather::transportVapour(air, 900.0);
    const size_t far = (size_t(b.nLat) - 1) * nLon + nLon / 4;
    expect(std::abs(transported[far] - uniform[far]) < 1e-12, "vapour does not correct remote cells", transported[far]);
    expect(transported[source - nLon] > 0.5, "northward transport crosses unequal polar band areas");
    double before = 0.0, after = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        expect(transported[i] >= 0.0 && transported[i] <= 1.5 + 1e-12, "CFL substeps keep vapour bounded", transported[i]);
        before += air.moisture[i] * b.weight[i / nLon];
        after += transported[i] * b.weight[i / nLon];
    }
    expect(std::abs(after / before - 1.0) < 1e-12, "closed spherical transport preserves total tracer mass", after / before);
    fill(air.moisture, 0.0);
    for (size_t i = 0; i < cells; ++i) air.stream[i] = -20.0 * geometry::PlanetRadius * b.mu[i / nLon];
    const size_t equator = size_t(b.nLat / 2) * nLon;
    air.moisture[equator + nLon - 1] = 1.0;
    expect(weather::transportVapour(air, 900.0)[equator] > 0.0, "eastward transport wraps the longitude seam");
}

void checkW6LavaSteamPlumeAndEndorheicRunoff(const World& world) {
    // 1. Active lava-ocean contact cell generates a localized boiling steam plume & cloud boost
    //    while strictly conserving the closed WaterCycleLedger.
    auto air = world.air;
    auto planet = world.planet;
    isolateAir(air);
    const size_t nLat = size_t(air.basis.nLat), nLon = size_t(air.basis.nLon);
    const size_t hotIdx = (nLat / 2) * nLon + nLon / 4;
    const size_t farIdx = (nLat / 2) * nLon + (3 * nLon) / 4;
    fill(air.landMask, 0.0); // ocean everywhere
    air.magma[hotIdx] = 1.0;
    air.waterLedger.oceanMassKg = 1.0e20;
    air.waterLedger.vapourMassKg = air.waterLedger.soilMassKg = air.waterLedger.snowpackMassKg =
        air.waterLedger.surfaceMassKg = air.waterLedger.lakeMassKg = 0.0;
    const double budgetBefore = air.waterLedger.totalMassKg();
    weather::stepSpectralAir(air, planet::planetSpectralAirContext(planet), world.instant, 900.0);
    expect(air.moisture[hotIdx] > air.moisture[farIdx] + 0.05 && air.cloudCover[hotIdx] > air.cloudCover[farIdx] + 0.02,
           "lava-ocean contact injects a localized boiling steam plume and cloud cover",
           air.moisture[hotIdx]);
    expect(std::abs(air.waterLedger.totalMassKg() / budgetBefore - 1.0) < 1e-13,
           "lava-ocean steam plume strictly conserves the atmospheric water ledger");

    // 2. Endorheic / ocean-free land runoff must NOT teleport water into oceanMassKg.
    auto dryAir = world.air;
    auto dryPlanet = world.planet;
    dryPlanet.ocean.surfaceWater = 0.0;
    dryPlanet.hydrology.freshwaterVolume = 0.0;
    isolateAir(dryAir);
    fill(dryAir.surfaceWater, 20.0);
    fill(dryAir.soilMoisture, 80.0);
    dryAir.waterLedger.oceanMassKg = 0.0;
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(nLon);
    double sSum = 0.0, soilSum = 0.0;
    for (size_t j = 0; j < nLat; ++j) {
        const double cellA = dryAir.basis.weight[j] * areaScale;
        for (size_t i = 0; i < nLon; ++i) {
            sSum += 20.0 * cellA;
            soilSum += 80.0 * cellA;
        }
    }
    dryAir.waterLedger.surfaceMassKg = sSum;
    dryAir.waterLedger.soilMassKg = soilSum;
    dryAir.waterLedger.vapourMassKg = dryAir.waterLedger.snowpackMassKg = dryAir.waterLedger.lakeMassKg = 0.0;
    const double dryBudget = dryAir.waterLedger.totalMassKg();
    weather::stepSpectralAir(dryAir, planet::planetSpectralAirContext(dryPlanet), world.instant, 900.0);
    expect(dryAir.waterLedger.oceanMassKg == 0.0
               && std::abs(dryAir.waterLedger.totalMassKg() / dryBudget - 1.0) < 1e-13,
           "ocean-free land runoff stays on land without teleporting mass into oceanMassKg",
           dryAir.waterLedger.oceanMassKg);
}

} // namespace

void testSphereWeather() {
    const auto world = makeWorld(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(3, 3, 5), 42);
    checkPoles(world);
    checkSignedAltitude(world);
    checkOrographicAdvection(world);
    checkLakeExchange(world);
    checkGeologicalLakeRelease();
    checkDeferredLakeFill();
    checkLocalTransport();
    checkW6LavaSteamPlumeAndEndorheicRunoff(world);
}
