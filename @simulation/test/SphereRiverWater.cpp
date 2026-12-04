// End-to-end flowing river, subgrid incised channel, and checkpoint tests (399 lines).
// Section inversion, bank storage, live reserve, and channel incision share one valley fixture.
#include "planet/fn/SurfaceContext.hpp"
#include "geometry/constant/Sphere.hpp"
#include "terrain/fn/Terrain.hpp"
#include "geometry/fn/Metric.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/fn/RiverSection.hpp"
#include "channels/fn/RiverWater.hpp"
#include "channels/type/Channels.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "landform/type/Landform.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "landform/type/Landform.hpp"
#include "channels/fn/RiverWater.hpp"
#include "channels/type/Channels.hpp"
#include "weather/fn/WeatherWater.hpp"
#include "water/fn/WaterFlow.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>

using namespace derivean;
using namespace derivean::planet;
using namespace derivean::hydrology;
using namespace derivean::geomorphology;
using namespace derivean::landform;
using namespace derivean::channels;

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
    const double q = area * std::pow(area / perimeter, 2.0 / 3.0) * std::sqrt(bank.slope) / hydrology::BedRoughness;
    const auto section = solveRiverSection(bank, q);
    require(std::abs(section.depthM - h) < 1e-12 && std::abs(section.speedMps * area - q) < 1e-12,
            "inverted Manning flow uses the actual asymmetric wetted perimeter");
    const auto bankfull = solveRiverSection(bank, 10.0 * q);
    require(bankfull.depthM == 2.0 && bankfull.dischargeM3ps < 10.0 * q,
            "bankfull cannot put additional water on the adjacent slope");
    require(riverBankVolume(60.0, 3.0, 1.5) == 37.5 && riverBankVolume(60.0, 3.0, 3.0) == 120.0,
            "the two exact affine triangle integrals account for the flooded prism");
}

planet::Planet valley() {
    planet::Planet planet;
    planet.seed = 42;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.topography.elevation.resize(n);
    planet.crust.basalt.resize(n);
    planet.crust.felsic.resize(n);
    planet.crust.sediment.resize(n);
    planet.crust.magmaShare.resize(n);
    planet.crust.geotherm.resize(n);
    planet.crust.digFloor.resize(n);
    planet.crust.basement.assign(n, petrology::Basement::Oceanic);
    planet.climate.temperature.assign(n, 292.0f);
    planet.climate.precipitation.assign(n, 2.0f);
    planet.ocean.marineCellM3.resize(n);
    const auto bed = [](geometry::Vec3 u) { return 4000.0 * u.x + 3000.0 * std::abs(u.z); };
    for (size_t i = 0; i < n; ++i) {
        planet.topography.elevation[i] = float(bed(grid.centre[i]));
        planet.crust.basalt[i] = 9000.0 * grid.area[i];
        planet.ocean.marineCellM3[i] = std::max(0.0, -750.0 - planet.topography.elevation[i]) * grid.area[i];
    }
    planet.ledger.waterInventory = planet.ocean.surfaceWater =
        std::accumulate(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
    ocean::settleStandingWater({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory}, false);

    auto landform = std::make_shared<Landform>();
    landform->grid = grid::makeDetailGrid(planet.grid);
    const auto& detail = *landform->grid;
    landform->relief.resize(detail.centre.size());
    landform->active.assign(n, 1);
    for (size_t i = 0; i < detail.centre.size(); ++i) {
        const auto anchor = grid::detailAnchorAt(detail, int32_t(i));
        if (std::any_of(anchor.v.begin(), anchor.v.end(), [&](int c) { return ocean::marineWetAt(planet.ocean, planet.topography.elevation, size_t(c)); }))
            continue;
        const double base = grid::sampleField(planet.topography.elevation, anchor);
        landform->relief[i][1] = float(bed(detail.centre[i]) - base);
    }
    planet.landform = std::move(landform);
    return planet;
}

double storedStanding(const planet::Planet& planet) {
    return std::accumulate(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), planet.hydrology.freshwaterVolume);
}

void checkRiverStorage() {
    const planet::Planet bare = valley();
    planet::Planet full = bare;
    RiverFunding funding;
    funding.marineAllowanceM3 = bare.ocean.marineCellM3;
    funding.availableM3 = bare.ocean.surfaceWater;
    [&]() { auto _c = planet::planetRiverWaterContext(full); return fillRivers(_c, funding, 1.0 / (365.25 * 86400.0), nullptr); }();
    require(!full.riverWater && full.ocean.marineCellM3 == bare.ocean.marineCellM3,
            "an interval too short for the funded flow leaves the donor untouched");
    [&]() { auto _c = planet::planetRiverWaterContext(full); return fillRivers(_c, funding, 10.0, nullptr); }();
    require(full.riverWater && !full.riverWater->banks.empty(), "a drained V-valley has resolved running water");

    planet::Planet capped = bare;
    funding.availableM3 = 0.25 * full.riverWater->volumeM3;
    [&]() { auto _c = planet::planetRiverWaterContext(capped); return fillRivers(_c, funding, 10.0, nullptr); }();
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
        const auto v = grid::detailFaceAt(detail, bank.face);
        const double area = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(
            detail.centre[v[0]], detail.centre[v[1]], detail.centre[v[2]]);
        geometryM3 += riverBankVolume(area, bank.riseM, bank.depthM);
    }
    require(std::abs(geometryM3 / river.volumeM3 - 1.0) < 1e-11 &&
            std::abs((storedStanding(capped) + river.volumeM3) / bare.ocean.surfaceWater - 1.0) < 1e-13,
            "the visible integral and remaining standing storage close the original water budget");

    const auto& bank = river.banks.front();
    const auto v = grid::detailFaceAt(detail, bank.face);
    const geometry::Vec3 a = detail.centre[v[(bank.bankCorner + 1) % 3]];
    const geometry::Vec3 b = detail.centre[v[(bank.bankCorner + 2) % 3]];
    const geometry::Vec3 c = detail.centre[v[bank.bankCorner]];
    const auto point = [&](double t) { return normalized((a + b) * (0.5 * (1.0 - t)) + c * t); };
    const double widthShare = bank.depthM / bank.riseM;
    const geometry::Vec3 channel = point(0.25 * widthShare);
    const auto wet = terrain::sampleTerrain(planet::planetTerrainContext(capped), channel);
    const auto outside = terrain::sampleTerrain(planet::planetTerrainContext(capped), point(std::midpoint(widthShare, 1.0)));
    const auto coarse = terrain::sampleTerrain(planet::planetTerrainContext(capped), channel, nullptr, bank.runM * widthShare * 2.0);
    require(std::abs(wet.riverLevel - wet.ground - 0.75 * bank.depthM) < 1e-7 &&
            terrain::waterSurface(wet) == wet.riverLevel && terrain::marineSurface(wet) == ocean::DryWaterLevel &&
            length(wet.riverVelocity) > 0.0 && std::abs(dot(wet.riverVelocity, channel)) < 1e-12 &&
            terrain::waterSurface(outside) == ocean::DryWaterLevel && coarse.riverLevel == ocean::DryWaterLevel,
            "the sampler distinguishes running freshwater from dry bank, coarse LOD and sea");

    // Local water-flow grid reads resolved river depth and velocity directly.
    const geometry::TangentAnchor anchor = geometry::anchorAt(channel);
    const water::WaterFlowGrid flowGrid = water::buildWaterFlowGrid(planet::planetTerrainContext(capped), geometry::Vec3{1, 0, 0}, anchor, 0.0, 0.0,
                                                      capped.ocean.seaLevel, 0.0, 0.0, 0.0, 0.0, 0.0);
    const water::WaterFlowSample flow = water::sampleWaterFlow(flowGrid, 0.0, 0.0, water::WaterMedium::Fresh);
    const geometry::Vec3 expectedLocal = geometry::ecefVectorToLocal(anchor, wet.riverVelocity);
    require(flow.valid && flow.medium == water::WaterMedium::Fresh &&
            std::hypot(flow.velX, flow.velZ) > 0.0 &&
            (flow.velX * expectedLocal.x + flow.velZ * expectedLocal.z) > 0.0,
            "water::WaterFlowGrid carries the resolved channel velocity downstream");

    // Checkpoint round-trip preserves river storage and sampled channel state identically.
    const auto bytes = serializePlanet(capped);
    const auto restored = deserializePlanet(bytes);
    require(restored.has_value() && restored->riverWater &&
            restored->riverWater->volumeM3 == river.volumeM3 &&
            restored->riverWater->banks.size() == river.banks.size() &&
            restored->riverWater->receipts.size() == river.receipts.size(),
            "checkpoint round-trip preserves river storage");
    const auto wetRestored = terrain::sampleTerrain(planet::planetTerrainContext(*restored), channel);
    require(wetRestored.riverLevel == wet.riverLevel &&
            wetRestored.riverVelocity.x == wet.riverVelocity.x &&
            wetRestored.riverVelocity.y == wet.riverVelocity.y &&
            wetRestored.riverVelocity.z == wet.riverVelocity.z,
            "checkpoint round-trip preserves sampled river level and velocity");

    [&]() { auto _c = planet::planetRiverWaterContext(capped); return fillRivers(_c, funding, 10.0, nullptr); }();
    require(capped.riverWater == snapshot, "repeated publication cannot charge the same reach again");
    [&]() { auto _c = planet::planetRiverWaterContext(capped); return drainRivers(_c); }();
    const auto dry = terrain::sampleTerrain(planet::planetTerrainContext(capped), channel);
    require(!capped.riverWater && terrain::waterSurface(dry) == ocean::DryWaterLevel && dry.ground == wet.ground &&
            std::abs(storedStanding(capped) / bare.ocean.surfaceWater - 1.0) < 1e-13,
            "downstream drainage returns exactly the running inventory and the bed survives");
}

void checkLiveReserve() {
    weather::SpectralAir air;
    air.landMask = {1.0};
    air.condensedReferenceKg = 1000.0;
    air.lakeTargetKg = {900.0};
    air.lakeWaterKg = {1000.0};
    auto& stock = air.waterLedger;
    stock.lakeMassKg = 1000.0;
    const weather::WeatherLakes lake{{1.0}, {900.0}};
    weather::syncWeatherLakes(air, lake, weather::GeologicalWaterTargets{0.0, 1000.0, 50.0});
    require(stock.riverMassKg == 50.0 && stock.lakeMassKg == 950.0 && stock.totalMassKg() == 1000.0,
            "live lake surplus funds the running reserve even if the marine mirror is empty");
    weather::syncWeatherLakes(air, lake, weather::GeologicalWaterTargets{0.0, 1000.0, 50.0});
    require(stock.riverMassKg == 50.0 && stock.lakeMassKg == 950.0,
            "repeated weather publication preserves the running reserve");
    weather::syncWeatherLakes(air, lake, weather::GeologicalWaterTargets{0.0, 1000.0, 0.0});
    require(stock.riverMassKg == 0.0 && stock.oceanMassKg == 50.0 && stock.totalMassKg() == 1000.0,
            "drained water returns to weather's exchangeable liquid without creating steam");

    // Uncondensed geological steam must never be converted into condensed river reserve.
    weather::SpectralAir steamAir;
    steamAir.landMask = {1.0};
    steamAir.condensedReferenceKg = 900.0;
    steamAir.lakeTargetKg = {900.0};
    steamAir.lakeWaterKg = {900.0};
    steamAir.waterLedger.lakeMassKg = 900.0;
    steamAir.waterLedger.uncondensedMassKg = 500.0;
    weather::syncWeatherLakes(steamAir, lake, weather::GeologicalWaterTargets{0.0, 900.0, 50.0});
    require(steamAir.waterLedger.riverMassKg == 0.0 &&
            steamAir.waterLedger.uncondensedMassKg == 500.0 &&
            steamAir.waterLedger.totalMassKg() == 1400.0,
            "uncondensed geological steam is never converted into running liquid");
}

void checkIncision() {
    // Analytic non-positive incised profile & zero-shoulder checks.
    constexpr double Frac = 0.15;
    double integral = 0.0;
    constexpr int GridN = 64;
    for (int i = 0; i < GridN; ++i) {
        for (int j = 0; j < GridN - i; ++j) {
            const auto sampleAt = [&](double a, double b) {
                const double c = 1.0 - a - b;
                const auto sample = sampleChannelProfile({a, b, c}, Frac);
                require(sample.value <= 0.0 && (c < Frac || sample.value == 0.0),
                        "incised channel profile never creates positive raised bank shoulders");
                integral += sample.value;
            };
            sampleAt((double(i) + 1.0 / 3.0) / GridN, (double(j) + 1.0 / 3.0) / GridN);
            if (i + j + 1 < GridN)
                sampleAt((double(i) + 2.0 / 3.0) / GridN, (double(j) + 2.0 / 3.0) / GridN);
        }
    }
    require(std::abs(integral / double(GridN * GridN) + channelCutShare(Frac)) < 2e-3,
            "incised channel profile integrates cleanly to -channelCutShare(f) without artificial shoulders");

    // Verify unified channel width matches Leopold & Maddock W_c = 4 * sqrt(Q).
    require(std::abs(channelWidth(100.0) - 40.0) < 1e-12 && channelWidth(0.0) == 0.0,
            "channelWidth uses unified 4*sqrt(Q) scaling");

    const planet::Planet bare = valley();
    planet::Planet planet = bare;
    auto bed = std::make_shared<Landform>(*bare.landform);
    const auto columns = readRiverTerrain(planet::planetLandformColumnContext(planet), nullptr);
    const auto flow = routeLandformChannels(*bed->grid, columns, bed->relief, nullptr);

    std::vector<tectonics::SurfaceExchange> paid(size_t(planet.grid->cells));
    double budget = 0.0;
    for (size_t i = 0; i < paid.size(); ++i) {
        paid[i].removedM3[1] = 2.0e11;
        budget += paid[i].removedM3[1];
    }
    auto shapes = evolveChannels(planet::planetChannelEvolutionContext(planet), *bed, nullptr, paid, &flow, 0.0);
    require(shapes && !shapes->cuts.empty(), "accepted basalt erosion allocates persistent subgrid channels");
    limitChannels(planet::planetChannelEvolutionContext(planet), *bed, *shapes);
    require(!shapes->cuts.empty(), "limited channels survive within the dry basalt valley");

    double remaining = 0.0;
    for (const auto& cell : paid) remaining += cell.removedM3[1];
    const double used = budget - remaining;
    double geometry = 0.0;
    for (const auto& reach : shapes->cuts) {
        require(reach.depthM[0] == 0.0 && reach.depthM[2] == 0.0 && reach.depthM[3] == 0.0,
                "a basalt debit cannot cut another material");
        for (int side = 0; side < 2; ++side)
            geometry += reach.depthM[1] * channelCutShare(reach.fraction[size_t(side)]) * geometry::PlanetRadius * geometry::PlanetRadius *
                        geometry::sphericalExcess(reach.rim[0], reach.rim[1], reach.rim[size_t(2 + side)]);
    }
    require(used > 0.0 && std::abs(geometry / used - 1.0) < 1e-10 && planet.crust.basalt == bare.crust.basalt,
            "each cut consumes its share of the accepted exchange without another stock debit");

    bed->channels = shapes;
    planet.landform = bed;
    const auto& original = shapes->cuts.front();
    const geometry::Vec3 center = normalized(original.rim[0] + original.rim[1]);
    const auto reference = terrain::sampleTerrain(planet::planetTerrainContext(bare), center);
    const auto dry = terrain::sampleTerrain(planet::planetTerrainContext(planet), center);
    require(std::abs(reference.ground - dry.ground - original.depthM[1]) < 1e-5 &&
            std::abs(reference.basaltM - dry.basaltM - original.depthM[1]) < 1e-5 &&
            terrain::waterSurface(dry) == ocean::DryWaterLevel,
            "the unpaid water snapshot leaves a dry cut in the gameplay terrain");
    const double footprint = 2.0 * shapes->widthM.front();
    require(terrain::sampleTerrain(planet::planetTerrainContext(planet), center, nullptr, footprint).ground ==
                terrain::sampleTerrain(planet::planetTerrainContext(bare), center, nullptr, footprint).ground,
            "unresolved incision averages out with its matching material restoration");

    // Rigid plate spin at the rotation pole preserves cut depth & center.
    Channels one;
    one.cuts.push_back(original);
    planet::Planet moving = bare;
    moving.lid.velocity.resize(size_t(moving.grid->cells));
    for (size_t i = 0; i < moving.lid.velocity.size(); ++i)
        moving.lid.velocity[i] = cross(center, moving.grid->centre[i]) * (geometry::PlanetRadius * 1.0e-8);
    const auto moved = evolveChannels(planet::planetChannelEvolutionContext(moving), *bed, &one, {}, nullptr, 1.0e6);
    require(moved && moved->cuts[0].depthM == original.depthM &&
            length(moved->cuts[0].rim[0] - original.rim[0]) * geometry::PlanetRadius > 100.0 &&
            length(normalized(moved->cuts[0].rim[0] + moved->cuts[0].rim[1]) - center) * geometry::PlanetRadius < 1.0,
            "a dry cut spins with its rock even at the plate's rotation pole");

    // Coastal still-water margin constrains cut depth so no unbooked seawater appears.
    planet::Planet shore = bare;
    auto shelf = std::make_shared<Landform>(*bare.landform);
    std::fill(shelf->relief.begin(), shelf->relief.end(), LandformLayers{});
    shore.landform = shelf;
    shore.ocean.seaLevel = 100.0;
    std::fill(shore.topography.elevation.begin(), shore.topography.elevation.end(), 101.0f);
    std::fill(shore.ocean.oceanMask.begin(), shore.ocean.oceanMask.end(), 1.0f);
    std::fill(shore.ocean.oceanWet.begin(), shore.ocean.oceanWet.end(), uint8_t(0));
    std::fill(shore.hydrology.freshwaterLevel.begin(), shore.hydrology.freshwaterLevel.end(), ocean::DryWaterLevel);
    std::fill(shore.ocean.marinePoolLevel.begin(), shore.ocean.marinePoolLevel.end(), ocean::DryWaterLevel);
    auto coastalCut = std::make_shared<Channels>(one);
    coastalCut->cuts[0].depthM[1] = 5.0;
    limitChannels(planet::planetChannelEvolutionContext(shore), *shelf, *coastalCut);
    require(coastalCut->cuts.size() == 1 && std::abs(coastalCut->cuts[0].depthM[1] - 1.0) < 1e-5,
            "a cut entering a dry marine halo uses the still-water margin of the whole footprint");
    shelf->channels = coastalCut;
    require(terrain::marineSurface(terrain::sampleTerrain(planet::planetTerrainContext(shore), center)) == ocean::DryWaterLevel,
            "the cut has no unbooked seawater below the former bank");

    // Funded river water fills the incised cut, survives checkpoint round-trip, and drains cleanly.
    RiverFunding funding{bare.ocean.marineCellM3, bare.ocean.surfaceWater};
    [&]() { auto _c = planet::planetRiverWaterContext(planet); return fillRivers(_c, funding, 10.0, nullptr); }();
    require(planet.riverWater && std::any_of(planet.riverWater->channels.begin(), planet.riverWater->channels.end(),
                 [](const RiverChannel& water) { return water.depthM > 0.0; }),
            "the funded river reads the same narrow cut in the solid snapshot");
    const auto current = size_t(std::find_if(planet.riverWater->channels.begin(), planet.riverWater->channels.end(),
        [](const RiverChannel& water) { return water.depthM > 0.0; }) - planet.riverWater->channels.begin());
    const auto& wetReach = shapes->cuts[current];
    const geometry::Vec3 wetAxis = normalized(wetReach.rim[0] + wetReach.rim[1]);
    const auto wet = terrain::sampleTerrain(planet::planetTerrainContext(planet), wetAxis);
    require(std::abs(wet.riverLevel - wet.ground - planet.riverWater->channels[current].depthM) < 1e-6,
            "the flooded profile matches its paid axis depth");

    const auto bytes = serializePlanet(planet);
    const auto restored = deserializePlanet(bytes);
    require(restored.has_value() && restored->landform && restored->landform->channels &&
            restored->landform->channels->cuts.size() == shapes->cuts.size() &&
            restored->riverWater && restored->riverWater->channels.size() == planet.riverWater->channels.size(),
            "checkpoint round-trip preserves persistent subgrid channels and their river water");
    const auto wetRestored = terrain::sampleTerrain(planet::planetTerrainContext(*restored), wetAxis);
    require(wetRestored.ground == wet.ground && wetRestored.riverLevel == wet.riverLevel &&
            wetRestored.riverVelocity.x == wet.riverVelocity.x &&
            wetRestored.riverVelocity.y == wet.riverVelocity.y &&
            wetRestored.riverVelocity.z == wet.riverVelocity.z,
            "checkpoint round-trip reproduces incised channel elevation and river flow bit-for-bit");

    [&]() { auto _c = planet::planetRiverWaterContext(planet); return drainRivers(_c); }();
    const auto drained = terrain::sampleTerrain(planet::planetTerrainContext(planet), wetAxis);
    require(drained.ground == wet.ground && terrain::waterSurface(drained) == ocean::DryWaterLevel,
            "the channel after runoff ceases still has its excavated bed");

    // Regression: advanceLandform on a routing step must account for non-zero advected
    // bed.relief inside evolveChannels even though next->active is filled only afterwards.
    {
        planet::Planet routed = bare;
        auto pre = std::make_shared<Landform>(*bare.landform);
        // Keep the full valley topography and drainage, but thin basalt to 100 m with -95 m
        // fine relief (leaving only 5 m of rock). If evolveChannels ignored bed.relief
        // while next->active is still zero, cuts would carve >> 5 m into phantom rock.
        for (int i = 0; i < routed.grid->cells; ++i) routed.crust.basalt[size_t(i)] = 100.0 * routed.grid->area[size_t(i)];
        for (size_t v = 0; v < pre->relief.size(); ++v) {
            const auto anchor = grid::detailAnchorAt(*pre->grid, int32_t(v));
            if (std::any_of(anchor.v.begin(), anchor.v.end(), [&](int c) { return ocean::marineWetAt(routed.ocean, routed.topography.elevation, size_t(c)); }))
                pre->relief[v] = {};
            else
                pre->relief[v] = {0.0f, -95.0f, 0.0f, 0.0f};
        }
        std::fill(pre->active.begin(), pre->active.end(), uint8_t(1));
        routed.landform = pre;
        routed.hydrology.landformExchange.assign(size_t(routed.grid->cells), tectonics::SurfaceExchange{});
        for (int i = 0; i < routed.grid->cells; ++i)
            routed.hydrology.landformExchange[size_t(i)].removedM3[1] = 2.0e11;
        routed.time += 16.0e6;
        [&]() { auto _c = planet::planetAdvanceLandformContext(routed); return advanceLandform(_c, nullptr, 0.0); }();
        require(routed.landform && routed.landform->channels && !routed.landform->channels->cuts.empty(),
                "advanceLandform routing regression forms persistent cuts to validate bed.relief");
        for (const auto& cut : routed.landform->channels->cuts) {
            // With base = 100 m and relief = -95 m, available basalt layer is <= 5 m (vs 100 m if relief were zeroed).
            require(cut.depthM[1] <= 5.01,
                    "advanceLandform respects non-zero bed.relief in evolveChannels");
        }
    }
}

} // namespace

void testSphereRiverWater() {
    checkSection();
    checkRiverStorage();
    checkLiveReserve();
    checkIncision();
    std::printf("SphereRiverWater PASSED\n");
}
