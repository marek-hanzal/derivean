#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/RiverSection.hpp"
#include "sphere/fn/SphereCheckpoint.hpp"
#include "sphere/fn/SphereDetailGrid.hpp"
#include "sphere/fn/SphereLandformFlow.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereRiverWater.hpp"
#include "sphere/fn/WeatherWater.hpp"
#include "sphere/type/SphereLandform.hpp"
#include "water/fn/WaterFlow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>

using namespace derivean::sim;

namespace {

void require(bool condition, const char* text) {
    if (condition) return;
    std::fprintf(stderr, "SphereRiverWater FAILED: %s\n", text);
    std::exit(1);
}

void checkSection() {
    const RiverSection bank{3.0, 6.0, 2.0, 3.0, 0.004};
    constexpr double h = 1.5;
    const double area = h * (2.25 + 3.0) * 0.5;
    const double perimeter = std::hypot(h, 2.25) + std::hypot(h, 3.0);
    const double q = area * std::pow(area / perimeter, 2.0 / 3.0) * std::sqrt(bank.slope) / BedRoughness;
    const auto section = solveRiverSection(bank, q);
    require(std::abs(section.depthM - h) < 1e-12 && std::abs(section.speedMps * area - q) < 1e-12,
            "inverted Manning flow uses the actual asymmetric wetted perimeter");
    const auto bankfull = solveRiverSection(bank, 10.0 * q);
    require(bankfull.depthM == 2.0 && bankfull.dischargeM3ps < 10.0 * q,
            "bankfull cannot put additional water on the adjacent slope");
    require(riverBankVolume(60.0, 3.0, 1.5) == 37.5 && riverBankVolume(60.0, 3.0, 3.0) == 120.0,
            "the two exact affine triangle integrals account for the flooded prism");
}

SpherePlanet valley() {
    SpherePlanet planet;
    planet.seed = 42;
    planet.grid = std::make_shared<const IcoGrid>(makeIcoGrid(2));
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.elevation.resize(n);
    planet.basalt.resize(n);
    planet.felsic.resize(n);
    planet.sediment.resize(n);
    planet.magmaShare.resize(n);
    planet.geotherm.resize(n);
    planet.digFloor.resize(n);
    planet.basement.assign(n, Basement::Oceanic);
    planet.temperature.assign(n, 292.0f);
    planet.precipitation.assign(n, 2.0f);
    planet.marineCellM3.resize(n);
    const auto bed = [](Vec3 u) { return 4000.0 * u.x + 3000.0 * std::abs(u.z); };
    for (size_t i = 0; i < n; ++i) {
        planet.elevation[i] = float(bed(grid.centre[i]));
        planet.basalt[i] = 9000.0 * grid.area[i];
        planet.marineCellM3[i] = std::max(0.0, -750.0 - planet.elevation[i]) * grid.area[i];
    }
    planet.ledger.waterInventory = planet.surfaceWater =
        std::accumulate(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
    settleSphereStandingWater(planet, false);

    auto landform = std::make_shared<SphereLandform>();
    landform->grid = makeSphereDetailGrid(planet.grid);
    const auto& detail = *landform->grid;
    landform->relief.resize(detail.centre.size());
    landform->active.assign(n, 1);
    for (size_t i = 0; i < detail.centre.size(); ++i) {
        const auto anchor = sphereDetailAnchorAt(detail, int32_t(i));
        if (std::any_of(anchor.v.begin(), anchor.v.end(), [&](int c) { return marineWetAt(planet, size_t(c)); }))
            continue;
        const double base = sampleField(planet.elevation, anchor);
        landform->relief[i][1] = float(bed(detail.centre[i]) - base);
    }
    planet.landform = std::move(landform);
    return planet;
}

double storedStanding(const SpherePlanet& planet) {
    return std::accumulate(planet.marineCellM3.begin(), planet.marineCellM3.end(), planet.freshwaterVolume);
}

void checkRiverStorage() {
    const SpherePlanet bare = valley();
    SpherePlanet full = bare;
    SphereRiverFunding funding;
    funding.marineAllowanceM3 = bare.marineCellM3;
    funding.availableM3 = bare.surfaceWater;
    fillSphereRivers(full, funding, 1.0 / (365.25 * 86400.0), nullptr);
    require(!full.riverWater && full.marineCellM3 == bare.marineCellM3,
            "an interval too short for the funded flow leaves the donor untouched");
    fillSphereRivers(full, funding, 10.0, nullptr);
    require(full.riverWater && !full.riverWater->banks.empty(), "a drained V-valley has resolved running water");

    SpherePlanet capped = bare;
    funding.availableM3 = 0.25 * full.riverWater->volumeM3;
    fillSphereRivers(capped, funding, 10.0, nullptr);
    require(capped.riverWater && std::abs(capped.riverWater->volumeM3 / funding.availableM3 - 1.0) < 1e-6,
            "an evaporation-short reach pays for a shallower, still flowing section");
    const auto snapshot = capped.riverWater;
    const auto& river = *snapshot;
    const auto& detail = *bare.landform->grid;
    double geometryM3 = 0.0;
    int32_t previous = -1;
    for (const auto& bank : river.banks) {
        require(bank.face > previous, "a bank face is assigned to only one reach");
        previous = bank.face;
        const auto v = sphereDetailFaceAt(detail, bank.face);
        const double area = PlanetRadius * PlanetRadius * sphericalExcess(
            detail.centre[v[0]], detail.centre[v[1]], detail.centre[v[2]]);
        geometryM3 += riverBankVolume(area, bank.riseM, bank.depthM);
    }
    require(std::abs(geometryM3 / river.volumeM3 - 1.0) < 1e-11 &&
            std::abs((storedStanding(capped) + river.volumeM3) / bare.surfaceWater - 1.0) < 1e-13,
            "the visible integral and remaining standing storage close the original water budget");

    const auto& bank = river.banks.front();
    const auto v = sphereDetailFaceAt(detail, bank.face);
    const Vec3 a = detail.centre[v[(bank.bankCorner + 1) % 3]];
    const Vec3 b = detail.centre[v[(bank.bankCorner + 2) % 3]];
    const Vec3 c = detail.centre[v[bank.bankCorner]];
    const auto point = [&](double t) { return normalized((a + b) * (0.5 * (1.0 - t)) + c * t); };
    const double widthShare = bank.depthM / bank.riseM;
    const Vec3 channel = point(0.25 * widthShare);
    const auto wet = sampleSphereTerrain(capped, channel);
    const auto outside = sampleSphereTerrain(capped, point(std::midpoint(widthShare, 1.0)));
    const auto coarse = sampleSphereTerrain(capped, channel, nullptr, bank.runM * widthShare * 2.0);
    require(std::abs(wet.riverLevel - wet.ground - 0.75 * bank.depthM) < 1e-7 &&
            sphereWaterSurface(wet) == wet.riverLevel && sphereMarineSurface(wet) == DryWaterLevel &&
            length(wet.riverVelocity) > 0.0 && std::abs(dot(wet.riverVelocity, channel)) < 1e-12 &&
            sphereWaterSurface(outside) == DryWaterLevel && coarse.riverLevel == DryWaterLevel,
            "the sampler distinguishes running freshwater from dry bank, coarse LOD and sea");

    // Local water-flow grid reads resolved river depth and velocity directly.
    const TangentAnchor anchor = anchorAt(channel);
    const WaterFlowGrid flowGrid = buildWaterFlowGrid(capped, Vec3{1, 0, 0}, anchor, 0.0, 0.0,
                                                      capped.seaLevel, 0.0, 0.0, 0.0, 0.0, 0.0);
    const WaterFlowSample flow = sampleWaterFlow(flowGrid, 0.0, 0.0, WaterMedium::Fresh);
    const Vec3 expectedLocal = ecefVectorToLocal(anchor, wet.riverVelocity);
    require(flow.valid && flow.medium == WaterMedium::Fresh &&
            std::hypot(flow.velX, flow.velZ) > 0.0 &&
            (flow.velX * expectedLocal.x + flow.velZ * expectedLocal.z) > 0.0,
            "WaterFlowGrid carries the resolved channel velocity downstream");

    // Checkpoint round-trip preserves river storage and sampled channel state identically.
    const auto bytes = serializeSpherePlanet(capped);
    const auto restored = deserializeSpherePlanet(bytes);
    require(restored.has_value() && restored->riverWater &&
            restored->riverWater->volumeM3 == river.volumeM3 &&
            restored->riverWater->banks.size() == river.banks.size() &&
            restored->riverWater->receipts.size() == river.receipts.size(),
            "checkpoint round-trip preserves river storage");
    const auto wetRestored = sampleSphereTerrain(*restored, channel);
    require(wetRestored.riverLevel == wet.riverLevel &&
            wetRestored.riverVelocity.x == wet.riverVelocity.x &&
            wetRestored.riverVelocity.y == wet.riverVelocity.y &&
            wetRestored.riverVelocity.z == wet.riverVelocity.z,
            "checkpoint round-trip preserves sampled river level and velocity");

    fillSphereRivers(capped, funding, 10.0, nullptr);
    require(capped.riverWater == snapshot, "repeated publication cannot charge the same reach again");
    drainSphereRivers(capped);
    const auto dry = sampleSphereTerrain(capped, channel);
    require(!capped.riverWater && sphereWaterSurface(dry) == DryWaterLevel && dry.ground == wet.ground &&
            std::abs(storedStanding(capped) / bare.surfaceWater - 1.0) < 1e-13,
            "downstream drainage returns exactly the running inventory and the bed survives");
}

void checkLiveReserve() {
    SpectralAir air;
    air.landMask = {1.0};
    air.condensedReferenceKg = 1000.0;
    air.lakeTargetKg = {900.0};
    air.lakeWaterKg = {1000.0};
    auto& stock = air.waterLedger;
    stock.lakeMassKg = 1000.0;
    const WeatherLakes lake{{1.0}, {900.0}};
    syncWeatherLakes(air, lake, GeologicalWaterTargets{0.0, 1000.0, 50.0});
    require(stock.riverMassKg == 50.0 && stock.lakeMassKg == 950.0 && stock.totalMassKg() == 1000.0,
            "live lake surplus funds the running reserve even if the marine mirror is empty");
    syncWeatherLakes(air, lake, GeologicalWaterTargets{0.0, 1000.0, 50.0});
    require(stock.riverMassKg == 50.0 && stock.lakeMassKg == 950.0,
            "repeated weather publication preserves the running reserve");
    syncWeatherLakes(air, lake, GeologicalWaterTargets{0.0, 1000.0, 0.0});
    require(stock.riverMassKg == 0.0 && stock.oceanMassKg == 50.0 && stock.totalMassKg() == 1000.0,
            "drained water returns to weather's exchangeable liquid without creating steam");

    // Uncondensed geological steam must never be converted into condensed river reserve.
    SpectralAir steamAir;
    steamAir.landMask = {1.0};
    steamAir.condensedReferenceKg = 900.0;
    steamAir.lakeTargetKg = {900.0};
    steamAir.lakeWaterKg = {900.0};
    steamAir.waterLedger.lakeMassKg = 900.0;
    steamAir.waterLedger.uncondensedMassKg = 500.0;
    syncWeatherLakes(steamAir, lake, GeologicalWaterTargets{0.0, 900.0, 50.0});
    require(steamAir.waterLedger.riverMassKg == 0.0 &&
            steamAir.waterLedger.uncondensedMassKg == 500.0 &&
            steamAir.waterLedger.totalMassKg() == 1400.0,
            "uncondensed geological steam is never converted into running liquid");
}

} // namespace

void testSphereRiverWater() {
    checkSection();
    checkRiverStorage();
    checkLiveReserve();
    std::printf("SphereRiverWater PASSED\n");
}
