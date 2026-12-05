#include "planet/fn/SurfaceContext.hpp"
#include "core/service/Workers.hpp"
#include "terrain/fn/Terrain.hpp"
#include "weather/constant/Weather.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcWedge.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "ocean/fn/Marine.hpp"
#include "channels/type/RiverWater.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "rheology/fn/Rheology.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <array>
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
    std::fprintf(stderr, "SphereVolcanic FAILED: %s (%.12g)\n", message, value);
    std::exit(1);
}

std::vector<seismology::GeoEvent> eruptions(const seismology::GeoSite& site, double from, double to) {
    std::vector<seismology::GeoEvent> events;
    volcanism::appendEruptions(std::span{&site, 1}, from, to, events);
    return events;
}

void checkChamber() {
    seismology::GeoSite chamber{.unitDir = {1.0, 0.0, 0.0}, .kind = seismology::GeoEventKind::Eruption,
                    .chamberM3 = 1e9, .magmaSupplyM3S = 1'000.0};
    expect(eruptions(chamber, 0.0, 1'000.0).empty(), "chamber remains quiet below pressure threshold");
    const auto events = eruptions(chamber, 0.0, 10'000.0);
    expect(events.size() == 2, "a chamber discharges and recharges twice over this interval", double(events.size()));
    const auto& first = events.front();
    expect(first.startSeconds == 1'000.0 && first.releasedVolumeM3 == 1e6,
           "failure time follows physical recharge and closes released volume", first.startSeconds);
    expect(events[1].startSeconds - first.startSeconds - first.durationSec == 1'000.0,
           "after discharge, pressure must reload before the next opening");
    const auto cut = eruptions(chamber, 2400.0, 5300.0);
    expect(cut.size() == 1 && cut.front().id == first.id, "window slicing recovers the same ongoing event");
    chamber.magmaSupplyM3S *= 2.0;
    const auto faster = eruptions(chamber, 0.0, 1'000.0);
    expect(faster.size() == 1 && faster.front().startSeconds == 500.0,
           "doubling supply halves recharge to the same failure pressure");
    chamber.magmaSupplyM3S = 0.0;
    expect(eruptions(chamber, 0.0, 100'000.0).empty(), "chamber without a magmatic source does not erupt");
    chamber.magmaSupplyM3S = 1e-12;
    expect(!volcanism::volcanicForecast(chamber, 0.0) && eruptions(chamber, 0.0, 1e15).empty(),
           "slow recharge may leave a chamber outside the live eruption calendar");
    chamber.silicic = true;
    chamber.chamberM3 *= 20.0;
    chamber.magmaSupplyM3S = 1'000.0;
    const auto larger = eruptions(chamber, 0.0, 120'000.0);
    expect(!larger.empty(), "large silicic chamber must reach its threshold");
    const double shortColumn = volcanism::plinianColumnOf(first).heightM;
    const double tallColumn = volcanism::plinianColumnOf(larger.front()).heightM;
    expect(larger.front().energyJoules > first.energyJoules * 50.0 && tallColumn > shortColumn * 3.0,
           "higher release energy drives a larger mass flux and higher column", tallColumn / shortColumn);
    const auto summary = seismology::summarizeGeoEvents(larger, chamber.unitDir);
    expect(summary.activeEruptions == 1 && summary.nearestEruptionKm == 0.0,
           "geo summary reports a source at its actual position");
    std::printf("  [Volcano] %.2f km mafic and %.2f km silicic columns, opening energies %.2g and %.2g J\n",
                shortColumn / 1e3, tallColumn / 1e3, first.energyJoules, larger.front().energyJoules);
}

void checkAsh(const planet::Planet& planet, seismology::GeoSite vent) {
    weather::SpectralAir dry = weather::makeSpectralAir(planet::planetSpectralAirContext(planet), 8);
    dry.storms.clear();
    std::fill(dry.eastWind.begin(), dry.eastWind.end(), 16.0);
    std::fill(dry.northWind.begin(), dry.northWind.end(), 0.0);
    std::fill(dry.precipitation.begin(), dry.precipitation.end(), 0.0);
    weather::SpectralAir wet = dry;
    std::fill(wet.precipitation.begin(), wet.precipitation.end(), 12e-3 / 3600.0);
    vent.chamberBirthSeconds = 0.0;
    vent.chamberM3 = 20e9;
    vent.magmaSupplyM3S = 10'000.0;
    vent.silicic = true;
    const auto events = eruptions(vent, 0.0, 20'000.0);
    expect(events.size() == 1, "one eruption overlaps the proof interval");
    const seismology::GeoEvent& event = events.front();
    const double onset = event.startSeconds;
    const auto young = volcanism::volcanicPlumeAt(dry, event, onset + 45.0);
    const auto mature = volcanism::volcanicPlumeAt(dry, event, onset + 1800.0);
    expect(young.heightM > 0.0 && mature.heightM > young.heightM && mature.umbrellaRadiusM > young.umbrellaRadiusM
           && mature.ashAloftKg > young.ashAloftKg && mature.umbrellaOpticalDepth > 0.0,
           "young column rises then grows an ash-fed umbrella", mature.umbrellaRadiusM);
    const auto tail = volcanism::volcanicPlumeAt(dry, event, onset + event.durationSec + volcanism::VolcanicColumnTailSeconds * 0.5);
    expect(tail.riseBaseM > 0.0 && tail.ashAloftKg > 0.0 && tail.heatWatts == 0.0
           && tail.feedFraction > 0.0 && tail.feedFraction < 1.0,
           "the remaining ash detaches and fades after the chamber stops feeding it");
    const auto ambient = weather::sampleAmbientSpectralAir(dry, vent.unitDir, vent.ventElevationM - dry.volcanic.datumM);
    const auto heated = volcanism::sampleVolcanicSpectralAir(dry, vent.unitDir, vent.ventElevationM - dry.volcanic.datumM, events, onset + 45.0);
    expect(heated.temperature > ambient.temperature + 10.0 && heated.humidity >= ambient.humidity,
           "the erupting vent heats and moistens its immediate atmosphere", heated.temperature - ambient.temperature);
    const double earlyShadow = volcanism::volcanicSunTransmissionAt(dry, events, mature.umbrellaCentre, vent.ventElevationM,
                                                          mature.umbrellaCentre, onset + 1800.0);
    expect(earlyShadow < 0.8 && dry.volcanic.puffs.empty(), "the attached ash umbrella shades the surface before weather catch-up", earlyShadow);

    const std::array one{vent};
    const double from = onset - 300.0, end = onset + 7200.0;
    for (double start = from; start < end; start += weather::WeatherStepSeconds) {
        const double dt = std::min(weather::WeatherStepSeconds, end - start);
        volcanism::advanceVolcanicForcing(dry, planet::planetVolcanicAshContext(planet), one, start, dt);
        volcanism::advanceVolcanicForcing(wet, planet::planetVolcanicAshContext(planet), one, start, dt);
    }
    expect(wet.volcanic.fallenKg > dry.volcanic.fallenKg, "rain increases fallout and removes airborne mass");
    const auto mass = [](const weather::SpectralAir& air) {
        return std::accumulate(air.volcanic.puffs.begin(), air.volcanic.puffs.end(), air.volcanic.fallenKg,
                               [](double sum, const weather::VolcanicAshPuff& puff) { return sum + puff.massKg; });
    };
    const double want = event.ashRateKgS * 7200.0;
    expect(std::abs(dry.volcanic.emittedKg - want) < want * 1e-12, "ash injected from exact interval overlap", dry.volcanic.emittedKg);
    expect(std::abs(mass(dry) - want) < want * 1e-12 && std::abs(mass(wet) - want) < want * 1e-12,
           "ash mass is conserved through dry settling and wet washout");
    const auto cloud = volcanism::volcanicAshCloudAt(dry, vent.unitDir);
    const auto frame = geometry::geographicFrame(vent.unitDir);
    const double drift = dot((cloud.unitDir - vent.unitDir) * geometry::PlanetRadius, frame.first);
    expect(cloud.source == event.id && drift > 1'000.0, "wind advects ash downwind from its source", drift);
    expect(volcanism::sampleVolcanicAir(dry, cloud.unitDir, 0.0).opticalDepth > 0.01
           && volcanism::sampleVolcanicAir(dry, vent.unitDir * -1.0, 0.0).opticalDepth == 0.0,
           "carried ash dims the sun downwind and leaves the antipode clean");
    double fallout = 0.0;
    for (int y = -8; y <= 8; ++y) for (int x = 0; x <= 20; ++x) {
        const geometry::Vec3 loc = normalized(vent.unitDir + (frame.first * x + frame.second * y) * (1000.0 / geometry::PlanetRadius));
        fallout = std::max(fallout, volcanism::volcanicAshFallAt(dry, loc));
    }
    expect(fallout > 1.0 && volcanism::volcanicAshFallAt(dry, vent.unitDir * -1.0) == 0.0 && dry.volcanic.fallRevision > 0,
           "ashfall is cumulative, spatially localized and available to the voxel engine", fallout);

    volcanism::advanceVolcanicForcing(dry, planet::planetVolcanicAshContext(planet), {}, end + event.durationSec, 900.0);
    expect(volcanism::volcanicAshCloudAt(dry, vent.unitDir).source == event.id && dry.volcanic.sources.empty(),
           "ash cloud persists after the vent stops emitting");
    std::printf("  [Volcano] %.3g kg emitted, %.3g kg fell dry and %.3g kg fell wet, %.1f km east, %.1f kg/m² peak within 20 km\n",
                want, dry.volcanic.fallenKg, wet.volcanic.fallenKg, drift / 1000.0, fallout);
}

void checkFallStorage() {
    weather::SpectralAir deposited;
    const geometry::Vec3 centre{1.0, 0.0, 0.0};
    volcanism::recordVolcanicFall(deposited.volcanic, centre, 900.0, 2'000.0);
    const weather::SpectralAir oldSnapshot = deposited;
    const double oldDose = volcanism::volcanicAshFallAt(oldSnapshot, centre);
    const auto pageCount = [](const weather::VolcanicAir& volcanic) {
        size_t count = 0;
        for (const auto& level : volcanic.fall)
            if (level) count += level->pages.size();
        return count;
    };
    const size_t pages = pageCount(deposited.volcanic);
    expect(pages > 0 && deposited.volcanic.fall == oldSnapshot.volcanic.fall,
           "snapshot copies share fall pages until a later write");
    for (int i = 0; i < 512; ++i) volcanism::recordVolcanicFall(deposited.volcanic, centre, 900.0, 2'000.0);
    expect(pageCount(deposited.volcanic) == pages && volcanism::volcanicAshFallAt(oldSnapshot, centre) == oldDose
           && std::abs(volcanism::volcanicAshFallAt(deposited, centre) / oldDose - 513.0) < 1e-10,
           "repeated fallout adds monotonic dose without retaining per-puff history or mutating old snapshots");
    const auto west = normalized(geometry::Vec3{1.0, -0.01 / geometry::PlanetRadius, 0.0});
    const auto east = normalized(geometry::Vec3{1.0, 0.01 / geometry::PlanetRadius, 0.0});
    expect(std::abs(volcanism::volcanicAshFallAt(deposited, west) - volcanism::volcanicAshFallAt(deposited, east)) < 1e-8,
           "fallout is continuous across zero longitude");
    std::printf("  [Volcano] 513 repeated deposits retained the same %zu pages\n", pages);
}

void checkTerrainIntercept(const planet::Planet& planet, const seismology::GeoSite& vent) {
    weather::SpectralAir overCrater = weather::makeSpectralAir(planet::planetSpectralAirContext(planet), 8);
    overCrater.storms.clear();
    std::fill(overCrater.eastWind.begin(), overCrater.eastWind.end(), 0.0);
    std::fill(overCrater.northWind.begin(), overCrater.northWind.end(), 0.0);
    std::fill(overCrater.precipitation.begin(), overCrater.precipitation.end(), 0.0);
    overCrater.volcanic.puffs.push_back({vent.unitDir, vent.ventElevationM + 30.0, 220.0, 2000.0, 1, 0});
    auto flatAir = overCrater;
    auto lowerRock = planet;
    for (auto& height : lowerRock.topography.elevation) height -= 1000.0f;
    lowerRock.ocean.surfaceWater = 0.0;
    ocean::solveSeaLevel({
        *lowerRock.grid, lowerRock.topography.elevation, lowerRock.ocean,
        {lowerRock.hydrology.freshwaterCellM3, lowerRock.hydrology.freshwaterLevel, lowerRock.hydrology.freshwaterVolume},
        lowerRock.riverWater ? lowerRock.riverWater->volumeM3 : 0.0, lowerRock.ledger.waterInventory,
        lowerRock.crust.primordialMafic.empty() ? std::span<const double>(lowerRock.crust.felsic) : std::span<const double>{}}, false);
    volcanism::advanceVolcanicForcing(overCrater, planet::planetVolcanicAshContext(planet), {}, 0.0, 10.0);
    volcanism::advanceVolcanicForcing(flatAir, planet::planetVolcanicAshContext(lowerRock), {}, 0.0, 10.0);
    expect(overCrater.volcanic.puffs.empty() && overCrater.volcanic.fallenKg == 2000.0
           && flatAir.volcanic.fallenKg == 0.0 && flatAir.volcanic.puffs.size() == 1,
           "settling particles are intercepted by the actual surface and stay airborne over lower ground");
}

void checkSlabRollbackAndBackArc() {
    // 1. Unit kinematics: old dense Mariana slab vs young warm buoyant Andean slab and
    //    upper-plate motion control (Lallemand et al. 2005; Heuret & Lallemand 2005;
    //    Schellart et al. 2007, 2008; Funiciello et al. 2008; Syracuse & Abers 2006).
    constexpr double DegPerRad = 180.0 / std::numbers::pi;
    const tectonics::SlabDynamics mariana = tectonics::computeSlabDynamics({90'000.0, 35'000.0, 3.6e6, 0.0, 0.04, 1.0});
    const tectonics::SlabDynamics andeanYoung = tectonics::computeSlabDynamics({25'000.0, 10'000.0, -0.5e6, 0.0, 0.04, 1.0});
    const tectonics::SlabDynamics retreatingUpper = tectonics::computeSlabDynamics({70'000.0, 26'000.0, 2.3e6, -0.02, 0.05, 1.0});
    const tectonics::SlabDynamics advancingUpper = tectonics::computeSlabDynamics({70'000.0, 26'000.0, 2.3e6, +0.03, 0.05, 1.0});

    expect(mariana.dipRad * DegPerRad > 55.0 && mariana.dipRad <= petrology::SlabMaxDipRad,
           "old 90 km dense oceanic slab steepens into Mariana dip regime", mariana.dipRad * DegPerRad);
    expect(andeanYoung.dipRad * DegPerRad <= 25.0 && andeanYoung.dipRad >= petrology::SlabMinDipRad,
           "young 25 km warm buoyant slab shallows into Andean dip regime", andeanYoung.dipRad * DegPerRad);
    expect(mariana.rollbackPropensity > 0.70 && mariana.rollbackSpeedMPerYr > 0.02,
           "old dense slab drives positive trench rollback", mariana.rollbackSpeedMPerYr);
    expect(andeanYoung.rollbackPropensity == 0.0 && andeanYoung.rollbackSpeedMPerYr == 0.0,
           "young buoyant slab has zero rollback propensity", andeanYoung.rollbackPropensity);
    expect(advancingUpper.dipRad < retreatingUpper.dipRad
           && advancingUpper.rollbackPropensity < retreatingUpper.rollbackPropensity
           && advancingUpper.arcOffsetM > retreatingUpper.arcOffsetM,
           "trenchward upper-plate advance flattens dip, suppresses rollback, and widens forearc");
    expect(mariana.arcOffsetM < 75'000.0 && andeanYoung.arcOffsetM > 210'000.0
           && mariana.arcPathM < andeanYoung.arcPathM
           && tectonics::slabBendRadiusM(mariana.dipRad) < tectonics::slabBendRadiusM(andeanYoung.dipRad),
           "dip-dependent arc geometry narrows Mariana forearc and tightens hinge bend radius",
           mariana.arcOffsetM / andeanYoung.arcOffsetM);
    const double marianaSuction = tectonics::slabTrenchSuctionNPerM(4.0e12, mariana.dipRad, mariana.rollbackPropensity);
    const double youngSuction = tectonics::slabTrenchSuctionNPerM(4.0e12, andeanYoung.dipRad, andeanYoung.rollbackPropensity);
    expect(marianaSuction > 1.0e12 && marianaSuction <= tectonics::MaxTrenchSuctionShare * tectonics::MaxNetSlabPullNPerM
           && youngSuction == 0.0,
           "trench suction is strong and bounded for Mariana rollback and zero for young buoyant slabs",
           marianaSuction);
    const petrology::ArcCornerFlow steepWedge = petrology::arcCornerFlow(30'000.0, 1.0e9, 1.0e11, mariana.dipRad);
    const petrology::ArcCornerFlow shallowWedge = petrology::arcCornerFlow(30'000.0, 1.0e9, 1.0e11, andeanYoung.dipRad);
    expect(steepWedge.solidM3 > 0.0 && shallowWedge.solidM3 > 0.0
           && steepWedge.thermalShare > shallowWedge.thermalShare,
           "steep Mariana wedge sustains hotter sub-arc corner flow than shallow Andean wedge",
           steepWedge.thermalShare - shallowWedge.thermalShare);

    // 2. Coupled spherical rheology + crust transport on L4: old dense 90 km oceanic slab
    //    drives overriding back-arc extension & crustal thinning vs young buoyant 25 km
    //    slab driving Andean-style overriding compression, with solver error <= 1.0.
    auto makeMarginPlanet = [](float donorLidM, bool addMaturePull, double donorMantlePushEast) {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
        const grid::IcoGrid& g = *p.grid;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.ocean.surfaceWater = 0.8 * p.ledger.waterInventory;
        std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
        std::fill(p.mantle.velEast.begin(), p.mantle.velEast.end(), 0.0);
        std::fill(p.mantle.velNorth.begin(), p.mantle.velNorth.end(), 0.0);
        p.tectonics.damage.assign(size_t(g.cells), 0.0f);
        p.tectonics.slabPullMass.assign(size_t(g.cells), {});
        p.topography.elevation.assign(size_t(g.cells), -3500.0f);
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(size_t(g.cells), 1);
        p.ocean.marineCellM3.assign(size_t(g.cells), 3500.0 * g.area[0]);
        constexpr double RidgeLon = 2.0 * std::numbers::pi / 3.0;
        for (int i = 0; i < g.cells; ++i) {
            const geometry::Vec3 c = g.centre[size_t(i)];
            const double lon = std::atan2(c.y, c.x);
            const double area = g.area[size_t(i)];
            if (lon > 0.0 && lon < RidgeLon) {
                p.lid.solidLid[size_t(i)] = donorLidM;
                p.crust.basalt[size_t(i)] = 7'000.0 * area;
                p.crust.felsic[size_t(i)] = 0.0;
            } else {
                // Overriding plate: warm hydrated arc/back-arc margin (lon in [-0.45, 0]) backed by
                // thicker dry stable continental interior behind lon < -0.45.
                const bool inBackArc = (lon <= 0.0 && lon > -0.45 && std::abs(c.z) <= 0.70);
                p.lid.solidLid[size_t(i)] = inBackArc ? 40'000.0f : 90'000.0f;
                p.crust.basalt[size_t(i)] = 7'000.0 * area;
                p.crust.felsic[size_t(i)] = inBackArc ? 25'000.0 * area : 35'000.0 * area;
                if (!inBackArc) {
                    p.topography.elevation[size_t(i)] = 200.0f;
                    p.ocean.oceanWet[size_t(i)] = 0;
                    p.ocean.marineCellM3[size_t(i)] = 0.0;
                }
            }
            if (std::abs(c.z) > 0.78) p.tectonics.damage[size_t(i)] = 0.92f;
            if (std::abs(lon - RidgeLon) < 0.12 && std::abs(c.z) <= 0.80) {
                p.lid.solidLid[size_t(i)] = 12'000.0f;
                p.tectonics.damage[size_t(i)] = 0.95f;
            }
            if (addMaturePull && lon > 0.0 && lon < RidgeLon - 0.14 && std::abs(c.z) <= 0.70) {
                for (int k = 0; k < g.degree[i]; ++k) {
                    const int nb = g.neighbors[i][k];
                    const double nLon = std::atan2(g.centre[size_t(nb)].y, g.centre[size_t(nb)].x);
                    if (nLon <= 0.0 && nLon > -0.4) {
                        const double edgeLen = g.edges[size_t(g.cellEdges[i][k])].length;
                        p.tectonics.slabPullMass[size_t(i)][k] = 4.2e12 * edgeLen / (tectonics::SlabStressGuideEfficiency * physics::Gravity);
                    }
                }
            }
        }
        if (donorMantlePushEast != 0.0 && p.mantle.basis) {
            const auto& mb = p.mantle.spectralBasis();
            for (int j = 0; j < mb.nLat; ++j) {
                const double sinLat = mb.mu[size_t(j)];
                for (int i = 0; i < mb.nLon; ++i) {
                    const double lon = std::atan2(mb.sinLon[size_t(i)], mb.cosLon[size_t(i)]);
                    if (lon > 0.0 && lon < RidgeLon && std::abs(sinLat) < 0.75)
                        p.mantle.velEast[size_t(j) * size_t(mb.nLon) + size_t(i)] = donorMantlePushEast;
                }
            }
        }
        p.ledger.initialFelsic = std::accumulate(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
        p.ledger.initialBasalt = std::accumulate(p.crust.basalt.begin(), p.crust.basalt.end(), 0.0) + p.ledger.interiorBasalt;
        return p;
    };

    planet::Planet rollbackPlanet = makeMarginPlanet(90'000.0f, true, 0.0);
    planet::Planet rollbackParallel = rollbackPlanet;
    planet::Planet andeanPlanet = makeMarginPlanet(25'000.0f, false, -0.08);
    const grid::IcoGrid& g4 = *rollbackPlanet.grid;
    std::vector<int> backArcCells;
    for (int i = 0; i < g4.cells; ++i) {
        const geometry::Vec3 c = g4.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        if (lon < -0.08 && lon > -0.42 && std::abs(c.z) < 0.55) backArcCells.push_back(i);
    }
    expect(backArcCells.size() >= 10, "L4 margin has a well-resolved back-arc strip", double(backArcCells.size()));

    core::Workers workers(4);
    double preBackArcFelsic = 0.0;
    for (int i : backArcCells) preBackArcFelsic += rollbackPlanet.crust.felsic[size_t(i)];
    for (int step = 0; step < 3; ++step) {
        const tectonics::PlateFlow rbFlow = tectonics::solvePlateRheology(planet::planetTectonicsContext(rollbackPlanet), 1.0e6, {}, nullptr);
        const tectonics::PlateFlow rbParFlow = tectonics::solvePlateRheology(planet::planetTectonicsContext(rollbackParallel), 1.0e6, {}, &workers);
        expect(rollbackPlanet.tectonics.lastSolveConverged && rollbackPlanet.tectonics.lastForceError <= 1.0,
               "Mariana rollback rheology converges strictly", rollbackPlanet.tectonics.lastForceError);
        bool velSame = rollbackPlanet.lid.velocity.size() == rollbackParallel.lid.velocity.size();
        for (size_t vi = 0; velSame && vi < rollbackPlanet.lid.velocity.size(); ++vi) {
            const geometry::Vec3 a = rollbackPlanet.lid.velocity[vi], b = rollbackParallel.lid.velocity[vi];
            velSame = (a.x == b.x && a.y == b.y && a.z == b.z);
        }
        expect(velSame && rollbackPlanet.lid.divergence == rollbackParallel.lid.divergence
               && rbFlow.flow.flux == rbParFlow.flow.flux,
               "trench-suction rheology is bit-identical between serial and parallel execution");
        tectonics::moveCrust(planet::planetCrustTransportContext(rollbackPlanet), rbFlow.flow.flux, 1.0e6, nullptr);
        tectonics::moveCrust(planet::planetCrustTransportContext(rollbackParallel), rbParFlow.flow.flux, 1.0e6, &workers);

        tectonics::solvePlateRheology(planet::planetTectonicsContext(andeanPlanet), 1.0e6, {}, nullptr);
        expect(andeanPlanet.tectonics.lastSolveConverged && andeanPlanet.tectonics.lastForceError <= 1.0,
               "Andean compression rheology converges strictly", andeanPlanet.tectonics.lastForceError);
    }
    double rbMeanDiv = 0.0, andeanMeanDiv = 0.0, postBackArcFelsic = 0.0;
    for (int i : backArcCells) {
        rbMeanDiv += double(rollbackPlanet.lid.divergence[size_t(i)]);
        andeanMeanDiv += double(andeanPlanet.lid.divergence[size_t(i)]);
        postBackArcFelsic += rollbackPlanet.crust.felsic[size_t(i)];
    }
    rbMeanDiv /= double(backArcCells.size());
    andeanMeanDiv /= double(backArcCells.size());
    expect(rbMeanDiv > 0.0 && postBackArcFelsic < preBackArcFelsic,
           "old dense Mariana slab rollback drives overriding back-arc extension and crustal thinning", rbMeanDiv);
    expect(andeanMeanDiv < 0.0,
           "young warm buoyant slab drives Andean-style overriding compression", andeanMeanDiv);

    // 3. Dynamic trench-to-arc projection & exact conservation on L5 (10,242 cells):
    //    steep 90 km Mariana slab delivers volcanic-arc water/rock strictly closer to the
    //    trench than a shallow 25 km Andean slab, with < 1e-12 rock/water/carbon/calcium drift.
    auto runArcOffsetExperiment = [](float donorLidM) {
        planet::Planet p = evolveStandardPlanet(42, 0.0);
        const grid::IcoGrid& g = *p.grid;
        const int edgeIndex = g.cellEdges[0][0];
        const int over = g.neighbors[0][0];
        const auto& edge = g.edges[size_t(edgeIndex)];
        const geometry::Vec3 toward = edge.normal * (edge.left == 0 ? 1.0 : -1.0);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
        p.lid.solidLid[0] = donorLidM;
        p.lid.solidLid[size_t(over)] = 45'000.0f;
        p.crust.magmaShare[0] = p.crust.magmaShare[size_t(over)] = 0.0f;
        const double basalt = 7'000.0 * g.area[0];
        p.crust.basalt[0] = basalt;
        p.crust.basalt[size_t(over)] = 7'000.0 * g.area[size_t(over)];
        p.crust.felsic[size_t(over)] = 25'000.0 * g.area[size_t(over)];
        p.ledger.interiorBasalt -= basalt + p.crust.basalt[size_t(over)];
        p.ledger.initialFelsic += p.crust.felsic[size_t(over)];
        p.crust.alteredCrust.resize(size_t(g.cells));
        const double boundWater = 30.0 * g.area[0];
        p.crust.alteredCrust[0] = {0.5 * boundWater, 0.5 * boundWater, 0.0};
        p.ledger.dissolvedWater = p.ledger.trappedWater = 0.0;
        p.ledger.boundWater = boundWater;
        const double carbonate = 0.01 * std::min(p.carbon.mantleMol, p.carbon.silicateCalciumMol);
        p.carbon.mantleMol -= carbonate;
        p.carbon.silicateCalciumMol -= carbonate;
        p.carbon.carbonateMol = carbonate;
        p.lid.velocity[0] = toward * 0.04;
        std::vector<double> compression(g.edges.size(), 0.0);
        compression[size_t(edgeIndex)] = 5.0e13;

        std::vector<tectonics::ArcSupply> totalArc(size_t(g.cells));
        double recordedDip = 0.0, recordedRollback = 0.0;
        bool delivered = false;
        for (int step = 0; step < 16 && !delivered; ++step) {
            const auto arc = tectonics::subductCrust(planet::planetSubductionContext(p), 0.75e6, nullptr, compression);
            if (!p.tectonics.underthrust.empty() && recordedDip == 0.0) {
                recordedDip = p.tectonics.underthrust.front().path.dipRad;
                recordedRollback = p.tectonics.underthrust.front().path.rollbackPropensity;
            }
            for (size_t i = 0; i < arc.size(); ++i) {
                totalArc[i].basalt += arc[i].basalt;
                totalArc[i].water += arc[i].water;
                totalArc[i].sweptAreaM2 += arc[i].sweptAreaM2;
                if (arc[i].water > 0.0 || arc[i].sweptAreaM2 > 0.0) delivered = true;
            }
            expect(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12 && waterBudgetError(p) < 1.0e-12
                   && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1.0e-12 && carbon::calciumBudgetError(planet::planetCarbonView(p)) < 1.0e-12,
                   "dynamic-dip subduction preserves rock, water, carbon, and calcium budgets to < 1e-12");
        }
        expect(delivered, "slab reaches 100 km arc depth and delivers fluid/corner flow");
        geometry::Vec3 centroid{};
        double weightSum = 0.0;
        for (size_t i = 0; i < totalArc.size(); ++i) {
            const double w = totalArc[i].water > 0.0 ? totalArc[i].water : totalArc[i].sweptAreaM2;
            if (w > 0.0) {
                expect(dot(g.centre[i], toward) > 0.0, "dynamic arc footprint stays on overriding side");
                centroid = centroid + g.centre[i] * w;
                weightSum += w;
            }
        }
        expect(weightSum > 0.0, "dynamic arc delivery has positive weight");
        const double offsetM = geometry::PlanetRadius * std::asin(std::clamp(dot(normalized(centroid), toward), -1.0, 1.0));
        return std::array{recordedDip, recordedRollback, offsetM};
    };

    const auto [dipMariana, rbMariana, offsetMariana] = runArcOffsetExperiment(90'000.0f);
    const auto [dipAndean, rbAndean, offsetAndean] = runArcOffsetExperiment(25'000.0f);
    expect(dipMariana * DegPerRad > 55.0 && dipAndean * DegPerRad <= 25.0
           && rbMariana > 0.70 && rbAndean == 0.0,
           "L5 subduction tracks steep rolling-back Mariana slab vs shallow Andean slab",
           (dipMariana - dipAndean) * DegPerRad);
    expect(offsetMariana < offsetAndean,
           "L5 dynamic trench-to-arc offset is strictly narrower for steep Mariana slab than shallow Andean slab",
           (offsetAndean - offsetMariana) * 1.0e-3);

    std::printf("  [SlabRollback] Mariana %.1f deg (rb=%.2f, arc=%.0f km, div=%+.2e/yr) vs Andean %.1f deg (rb=%.2f, arc=%.0f km, div=%+.2e/yr)\n",
                dipMariana * DegPerRad, rbMariana, offsetMariana * 1.0e-3, rbMeanDiv,
                dipAndean * DegPerRad, rbAndean, offsetAndean * 1.0e-3, andeanMeanDiv);
}

void checkArcWaterCarbonAndIntrusionSpecies() {
    auto makeArcHost = [](double surfaceWaterM3, double divergencePerYr) {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
        const grid::IcoGrid& g = *p.grid;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1580.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.lithosphereM = 60'000.0;
        p.ledger.dissolvedWater = 0.0;
        p.ledger.trappedWater = 0.0;
        p.ocean.surfaceWater = surfaceWaterM3;
        p.ocean.marineCellM3.clear();
        p.hydrology.freshwaterCellM3.clear();
        std::fill(p.lid.solidLid.begin(), p.lid.solidLid.end(), 60'000.0f);
        std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
        std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0);
        std::fill(p.lid.divergence.begin(), p.lid.divergence.end(), 0.0f);
        p.tectonics.damage.assign(size_t(g.cells), 0.0f);
        p.crust.basalt[0] = 25'000.0 * g.area[0]; // ~0.73 GPa Moho inside 0.4–1.0 GPa fractionation window
        p.ledger.interiorBasalt -= p.crust.basalt[0];
        p.crust.alteredCrust.resize(size_t(g.cells));
        if (divergencePerYr > 0.0) {
            p.lid.divergence[0] = float(divergencePerYr);
            p.tectonics.damage[0] = 1.0f;
        }
        p.tectonics.arcSupply.resize(size_t(g.cells));
        const double slab = 500.0 * g.area[0];
        p.tectonics.arcSupply[0].basalt = slab;
        p.tectonics.arcSupply[0].water = 0.025 * slab * petrology::BasaltDensity / physics::LiquidEquivalentDensity;
        return p;
    };

    // 1. Dry arc (zero actual slab-supplied surface water absorbed) vs hydrated arc,
    //    plus mixed ridge+arc differential extrusion species conservation (#54 Item 1).
    planet::Planet dryArc = makeArcHost(0.0, 0.0);
    planet::Planet wetArc = makeArcHost(1.0e16, 0.0);
    planet::Planet mixedArc = makeArcHost(1.0e16, 2.0e-8);
    planet::applyHeatPipeResult(dryArc, magmatism::stepHeatPipes(planet::planetHeatPipesContext(dryArc), 1.0e6));
    planet::applyHeatPipeResult(wetArc, magmatism::stepHeatPipes(planet::planetHeatPipesContext(wetArc), 1.0e6));
    planet::applyHeatPipeResult(mixedArc, magmatism::stepHeatPipes(planet::planetHeatPipesContext(mixedArc), 1.0e6));

    const double dryFelsic = dryArc.crust.felsic[0]
        + (dryArc.crust.magmaticCrust.empty() ? 0.0 : dryArc.crust.magmaticCrust[0].felsic.volume);
    const double wetFelsic = wetArc.crust.felsic[0]
        + (wetArc.crust.magmaticCrust.empty() ? 0.0 : wetArc.crust.magmaticCrust[0].felsic.volume);
    const double mixedFelsic = mixedArc.crust.felsic[0]
        + (mixedArc.crust.magmaticCrust.empty() ? 0.0 : mixedArc.crust.magmaticCrust[0].felsic.volume);
    expect(dryArc.ledger.felsicFromBasalt == 0.0 && dryFelsic == 0.0,
           "dry arc with zero actual supplied water yields 0 hydrous-fractionated felsic rock", dryFelsic);
    expect(wetArc.ledger.felsicFromBasalt > 0.0 && wetFelsic > 0.0
           && tectonics::rockBudgetError(planet::planetRockBudgetInput(wetArc)) < 1.0e-12 && waterBudgetError(wetArc) < 1.0e-12,
           "hydrated arc yields positive felsic rock and closes rock/water ledgers to < 1e-12", wetFelsic);
    expect(mixedFelsic > 0.0 && mixedFelsic <= wetFelsic * 1.05
           && tectonics::rockBudgetError(planet::planetRockBudgetInput(mixedArc)) < 1.0e-12 && waterBudgetError(mixedArc) < 1.0e-12,
           "co-located ridge opening does not fabricate extra arc felsic yield and conserves all species", mixedFelsic);

    // 2. Undegassed dissolved magmatic carbon transport & exact (< 1e-12) conservation (#58 Item 4).
    planet::Planet carb = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const grid::IcoGrid& g = *carb.grid;
    carb.state.magmaOceanClosed = true;
    carb.state.mantlePotentialKelvin = 1620.0;
    carb.climate.surfaceKelvin = 288.0;
    carb.state.surfaceThermalResponse = 0.0;
    carb.state.lithosphereM = 60'000.0;
    std::fill(carb.lid.solidLid.begin(), carb.lid.solidLid.end(), 60'000.0f);
    std::fill(carb.crust.magmaShare.begin(), carb.crust.magmaShare.end(), 0.0f);
    std::fill(carb.mantle.temp.begin(), carb.mantle.temp.end(), 0.0);
    std::fill(carb.mantle.divergence.begin(), carb.mantle.divergence.end(), 0.0);
    std::fill(carb.lid.divergence.begin(), carb.lid.divergence.end(), 0.0f);
    carb.tectonics.damage.assign(size_t(g.cells), 0.0f);
    carb.crust.basalt[0] = 20'000.0 * g.area[0]; // ~0.59 GPa confining pressure retains dissolved CO2
    carb.ledger.interiorBasalt -= carb.crust.basalt[0];
    carb.lid.divergence[0] = 5.0e-8f;
    carb.tectonics.damage[0] = 1.0f;

    const auto fullCarbonErr = [](const planet::Planet& p) {
        const auto& c = p.carbon;
        const double total = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + c.mantleMol + c.dissolvedMol
            + c.carbonateMol + c.buriedCarbonateMol + c.slabMol + magmatism::magmaticCrustCarbonMol(p.crust);
        return std::abs(total - c.inventoryMol) / std::max(1.0, c.inventoryMol);
    };
    const double mantle0 = carb.carbon.mantleMol;
    const double atm0 = carbon::atmosphericCarbonMol(planet::planetCarbonView(carb));
    planet::applyHeatPipeResult(carb, magmatism::stepHeatPipes(planet::planetHeatPipesContext(carb), 0.2e6));
    const double magmaC = magmatism::magmaticCrustCarbonMol(carb.crust);
    const double dMantle = mantle0 - carb.carbon.mantleMol;
    const double dAtm = carbon::atmosphericCarbonMol(planet::planetCarbonView(carb)) - atm0;
    expect(magmaC > 0.0 && dMantle > dAtm
           && std::abs((dAtm + magmaC) - dMantle) / std::max(1.0, mantle0) < 1.0e-12
           && fullCarbonErr(carb) < 1.0e-12,
           "undegassed extracted mantle carbon is stored in magmaticCrust and conserved to < 1e-12", magmaC);

    // Branch A: lid opens -> dissolved magmatic carbon returns cleanly to mantle.
    planet::Planet drained = carb;
    drained.lid.divergence[0] = 0.0f;
    drained.lid.solidLid[0] = 0.0f;
    const double mantleBeforeDrain = drained.carbon.mantleMol;
    planet::applyHeatPipeResult(drained, magmatism::stepHeatPipes(planet::planetHeatPipesContext(drained), 1.0e6));
    expect(magmatism::magmaticCrustCarbonMol(drained.crust) == 0.0
           && std::abs((drained.carbon.mantleMol - mantleBeforeDrain) - magmaC) / std::max(1.0, mantleBeforeDrain) < 1.0e-12
           && fullCarbonErr(drained) < 1.0e-12,
           "lid opening returns dissolved magmatic carbon conservatively to the mantle");

    // Branch B: deep intrusion (> 2 km) solidifies in-place -> dissolved CO2 returns to mantle
    // while surface lava/felsic CO2 exsolves to atmosphere, conserving total carbon to < 1e-12.
    planet::Planet shallow = carb;
    const double lavaC = carb.crust.magmaticCrust[0].lava.carbonMol + carb.crust.magmaticCrust[0].felsic.carbonMol;
    const double intrC = carb.crust.magmaticCrust[0].intrusion.carbonMol;
    carb.lid.divergence[0] = 0.0f;
    const double atmBeforeCool = carbon::atmosphericCarbonMol(planet::planetCarbonView(carb));
    const double mantleBeforeCool = carb.carbon.mantleMol;
    for (int s = 0; s < 5 && magmatism::magmaticCrustCarbonMol(carb.crust) > 0.0; ++s)
        planet::applyHeatPipeResult(carb, magmatism::stepHeatPipes(planet::planetHeatPipesContext(carb), 5.0e8));
    expect(magmatism::magmaticCrustCarbonMol(carb.crust) == 0.0
           && std::abs((carbon::atmosphericCarbonMol(planet::planetCarbonView(carb)) - atmBeforeCool) - lavaC) / std::max(1.0, atmBeforeCool + magmaC) < 1.0e-12
           && std::abs((carb.carbon.mantleMol - mantleBeforeCool) - intrC) / std::max(1.0, mantleBeforeCool) < 1.0e-12
           && fullCarbonErr(carb) < 1.0e-12,
           "deep solidification sequesters intrusion CO2 to mantle and vents lava CO2 to atmosphere",
           magmatism::magmaticCrustCarbonMol(carb.crust));

    // Branch C: shallow emplacement (<= CrustHydrationDepthM) vents all dissolved CO2 to atmosphere.
    shallow.lid.divergence[0] = 0.0f;
    shallow.crust.basalt[0] = 1'000.0 * g.area[0];
    shallow.ledger.initialBasalt -= 19'000.0 * g.area[0];
    const double atmBeforeShallow = carbon::atmosphericCarbonMol(planet::planetCarbonView(shallow));
    for (int s = 0; s < 5 && magmatism::magmaticCrustCarbonMol(shallow.crust) > 0.0; ++s)
        planet::applyHeatPipeResult(shallow, magmatism::stepHeatPipes(planet::planetHeatPipesContext(shallow), 5.0e8));
    expect(magmatism::magmaticCrustCarbonMol(shallow.crust) == 0.0
           && std::abs((carbon::atmosphericCarbonMol(planet::planetCarbonView(shallow)) - atmBeforeShallow) - magmaC) / std::max(1.0, atmBeforeShallow + magmaC) < 1.0e-12
           && fullCarbonErr(shallow) < 1.0e-12,
           "shallow crystallization exsolves dissolved magmatic carbon conservatively to the atmosphere",
           magmatism::magmaticCrustCarbonMol(shallow.crust));

    std::printf("  [ArcWaterCarbon] dryFelsic=%.1f, wetFelsic=%.3g m³, dissolvedMagmaC=%.3g mol\n",
                dryFelsic, wetFelsic, magmaC);
}

void checkMoltenColumnMassAndPressure() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const double area = base.grid->area[0];
    base.state.magmaOceanClosed = true;
    base.state.mantlePotentialKelvin = 1600.0;
    base.climate.surfaceKelvin = 1600.0; // zero thermal contrast isolates pure rock mass & buoyancy
    base.state.surfaceThermalResponse = 0.0;
    base.ocean.surfaceWater = 0.0;
    std::fill(base.lid.solidLid.begin(), base.lid.solidLid.end(), 80'000.0f);
    std::fill(base.crust.magmaShare.begin(), base.crust.magmaShare.end(), 0.0f);
    std::fill(base.mantleTemp.begin(), base.mantleTemp.end(), 0.0f);
    std::fill(base.crust.basalt.begin(), base.crust.basalt.end(), 0.0);
    std::fill(base.crust.felsic.begin(), base.crust.felsic.end(), 0.0);

    // 1. 10 km lava sitting on 10 km solid basalt vs 20 km solid basalt: identical overburden pressure.
    planet::Planet solidCol = base;
    solidCol.crust.basalt[0] = 20'000.0 * area;
    planet::Planet lavaCol = base;
    lavaCol.crust.basalt[0] = 10'000.0 * area;
    lavaCol.crust.magmaticCrust.resize(size_t(base.grid->cells));
    lavaCol.crust.magmaticCrust[0].lava.volume = 10'000.0 * area;

    const tectonics::ColumnLoad solidLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(solidCol), 0);
    const tectonics::ColumnLoad lavaLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(lavaCol), 0);
    const tectonics::ColumnLoad solidSub = tectonics::subductionColumnAt(planet::planetColumnLoadView(solidCol), 0, 80'000.0);
    const tectonics::ColumnLoad lavaSub = tectonics::subductionColumnAt(planet::planetColumnLoadView(lavaCol), 0, 80'000.0);
    const double expectedExpandM = 10'000.0 * (1.0 / petrology::MoltenDensityFactor - 1.0);
    expect(std::abs(lavaLoad.basaltBaseLoadKgM2 - solidLoad.basaltBaseLoadKgM2)
               / solidLoad.basaltBaseLoadKgM2 < 1.0e-12
           && std::abs(lavaSub.basaltBaseLoadKgM2 - solidSub.basaltBaseLoadKgM2)
               / solidSub.basaltBaseLoadKgM2 < 1.0e-12,
           "10 km molten lava conserves 100% of rock mass and lithostatic overburden pressure (0 MPa loss)",
           (lavaLoad.basaltBaseLoadKgM2 - solidLoad.basaltBaseLoadKgM2) * physics::Gravity * 1.0e-6);
    expect(std::abs((lavaLoad.crustM - solidLoad.crustM) - expectedExpandM) < 1.0e-6
           && std::abs((lavaLoad.airyM - solidLoad.airyM) - expectedExpandM) < 1.0e-6,
           "molten lava expresses exact fusion volume expansion buoyancy", lavaLoad.airyM - solidLoad.airyM);

    // 2. 10 km molten mafic intrusion beneath 10 km solid basalt: 0 MPa mass loss + exact expansion buoyancy.
    planet::Planet intrCol = base;
    intrCol.crust.basalt[0] = 10'000.0 * area;
    intrCol.crust.magmaticCrust.resize(size_t(base.grid->cells));
    intrCol.crust.magmaticCrust[0].intrusion.volume = 10'000.0 * area;
    const tectonics::ColumnLoad intrLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(intrCol), 0);
    const double solidMass = (solidLoad.crustM - solidLoad.airyM) * petrology::AsthenosphereDensity;
    const double intrMass = (intrLoad.crustM - intrLoad.airyM) * petrology::AsthenosphereDensity;
    expect(std::abs(intrMass - solidMass) / solidMass < 1.0e-12
           && std::abs((intrLoad.airyM - solidLoad.airyM) - expectedExpandM) < 1.0e-6,
           "10 km molten mafic intrusion conserves 100% of rock mass while expressing thermal expansion buoyancy",
           (intrMass - solidMass) * physics::Gravity * 1.0e-6);

    std::printf("  [MoltenColumn] massDelta=%.2e MPa, fusionBuoyancy=+%.1f m\n",
                (intrMass - solidMass) * physics::Gravity * 1.0e-6, intrLoad.airyM - solidLoad.airyM);
}

void checkHydroIsostaticClosureAndPublishReadOnly() {
    // 1. Oceanic hydro-isostatic flexure <-> sea-level fixed-point convergence (#54 Item 3).
    planet::Planet ocean = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const grid::IcoGrid& g = *ocean.grid;
    ocean.state.magmaOceanClosed = true;
    ocean.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    ocean.climate.surfaceKelvin = 288.0;
    ocean.state.surfaceThermalResponse = 0.0;
    ocean.state.lithosphereM = 60'000.0;
    ocean.state.mantleHeatFlux = 0.06;
    ocean.ledger.dissolvedWater = 0.0;
    ocean.ledger.trappedWater = 0.0;
    std::fill(ocean.lid.solidLid.begin(), ocean.lid.solidLid.end(), 60'000.0f);
    std::fill(ocean.crust.magmaShare.begin(), ocean.crust.magmaShare.end(), 0.0f);
    std::fill(ocean.mantle.temp.begin(), ocean.mantle.temp.end(), 0.0);
    std::fill(ocean.mantleTemp.begin(), ocean.mantleTemp.end(), 0.0f);
    double oceanVol = 0.0;
    for (int i = 0; i < g.cells; ++i) {
        ocean.crust.basalt[size_t(i)] = 7'000.0 * g.area[size_t(i)];
        ocean.ocean.marineCellM3[size_t(i)] = 3'500.0 * g.area[size_t(i)];
        oceanVol += ocean.ocean.marineCellM3[size_t(i)];
    }
    ocean.ocean.surfaceWater = oceanVol;
    ocean.ledger.waterInventory = oceanVol;
    ocean.ocean.seaLevel = 0.0;
    ocean.ocean.oceanWet.assign(size_t(g.cells), 1);
    isostasy::updateElevation(planet::planetElevationContext(ocean));
    ocean::settleStandingWater({
        *ocean.grid, ocean.topography.elevation, ocean.ocean,
        {ocean.hydrology.freshwaterCellM3, ocean.hydrology.freshwaterLevel, ocean.hydrology.freshwaterVolume},
        ocean.riverWater ? ocean.riverWater->volumeM3 : 0.0, ocean.ledger.waterInventory}, false, false);
    // Perturb oceanic crust uniformly by +3 km (triggers ~453 m / -213 m oscillation without closure).
    for (int i = 0; i < g.cells; ++i) ocean.crust.basalt[size_t(i)] += 3'000.0 * g.area[size_t(i)];
    ocean.ledger.initialBasalt = std::accumulate(ocean.crust.basalt.begin(), ocean.crust.basalt.end(), 0.0)
        + ocean.ledger.interiorBasalt;
    ocean.nextStepYears = 1.0e5;
    expect(stepPlanet(ocean, 1.0e5), "oceanic hydro-isostatic probe advances one step");
    const double seaAfterStep = ocean.ocean.seaLevel;
    const std::vector<float> elevAfterStep = ocean.topography.elevation;
    isostasy::updateElevation(planet::planetElevationContext(ocean));
    ocean::settleStandingWater({
        *ocean.grid, ocean.topography.elevation, ocean.ocean,
        {ocean.hydrology.freshwaterCellM3, ocean.hydrology.freshwaterLevel, ocean.hydrology.freshwaterVolume},
        ocean.riverWater ? ocean.riverWater->volumeM3 : 0.0, ocean.ledger.waterInventory}, false, false);
    const double residualSeaM = std::abs(ocean.ocean.seaLevel - seaAfterStep);
    double residualElevM = 0.0;
    for (size_t i = 0; i < elevAfterStep.size(); ++i)
        residualElevM = std::max(residualElevM, std::abs(double(ocean.topography.elevation[i]) - double(elevAfterStep[i])));
    expect(residualSeaM < 0.5 && residualElevM < 0.5 && waterBudgetError(ocean) < 1.0e-12,
           "hydro-isostatic flexure-sea-level closure converges to < 0.5 m with exact water conservation",
           std::max(residualSeaM, residualElevM));

    // 2. Read-only publishSurface & bit-identical continuous vs interrupted geotherm (#56 Item 1).
    const planet::Planet continuous = evolvePlanet(42, 2.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    planet::Planet mid = evolvePlanet(42, 1.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const std::vector<float> geothermBefore = mid.crust.geotherm;
    const std::vector<float> digFloorBefore = mid.crust.digFloor;
    publishPlanetSurface(mid);
    expect(mid.crust.geotherm == geothermBefore && mid.crust.digFloor == digFloorBefore,
           "publishPlanetSurface never mutates authoritative geotherm or digFloor");
    const planet::Planet resumed = seekPlanet(mid, 2.0e6);
    expect(resumed.crust.geotherm == continuous.crust.geotherm && resumed.crust.digFloor == continuous.crust.digFloor
           && resumed.topography.elevation == continuous.topography.elevation && resumed.ledger.eroded == continuous.ledger.eroded,
           "continuous vs published/resumed evolution is bit-identical for geotherm, elevation, and erosion");

    // 3. Hot dry thermal decarbonation runs during normal evolution when surfaceWater == 0 (#58 Item 3a).
    planet::Planet hotDry = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    hotDry.state.magmaOceanClosed = true;
    hotDry.state.mantlePotentialKelvin = 1600.0;
    hotDry.climate.surfaceKelvin = 1150.0;
    hotDry.state.surfaceThermalResponse = 0.0;
    hotDry.ocean.surfaceWater = 0.0;
    hotDry.ledger.waterInventory = 0.0;
    hotDry.ledger.dissolvedWater = 0.0;
    hotDry.ledger.trappedWater = 0.0;
    hotDry.ocean.marineCellM3.assign(size_t(hotDry.grid->cells), 0.0);
    hotDry.hydrology.freshwaterCellM3.assign(size_t(hotDry.grid->cells), 0.0);
    const double carbSeed = 1.0e20;
    hotDry.carbon.mantleMol -= carbSeed;
    hotDry.carbon.silicateCalciumMol -= carbSeed;
    hotDry.carbon.carbonateMol = carbSeed;
    hotDry.nextStepYears = 1.0e5;
    expect(stepPlanet(hotDry, 1.0e5), "hot dry planet advances one geological step");
    expect(hotDry.carbon.carbonateMol < carbSeed,
           "hot dry planet (> 900 K, surfaceWater == 0) executes Urey thermal decarbonation",
           hotDry.carbon.carbonateMol / carbSeed);

    std::printf("  [HydroAndPublish] hydroResidual=%.3f m, dryDecarbRemaining=%.3g\n",
                std::max(residualSeaM, residualElevM), hotDry.carbon.carbonateMol / carbSeed);
}

void checkSlabThermalStateOwnership() {
    // 1. advanceSlabPath exports positive deliveredThermalDeficitJ directly from slab intake.
    tectonics::SlabPath path;
    tectonics::SlabPathIntake intake;
    intake.material.basalt = 7'000.0 * 1.0e10;
    intake.basaltTopPressurePa = 1.0e5;
    intake.basaltBasePressurePa = 1.0e5 + physics::Gravity * petrology::BasaltDensity * 7'000.0;
    intake.basaltKelvin = 450.0;
    intake.basaltTemperatureSpanK = 200.0;
    intake.thermalThicknessM = 75'000.0;
    intake.thermalExcessKg = 2.0e16;
    const tectonics::SlabPathAdvance adv = tectonics::advanceSlabPath(path, 350'000.0, intake, 5.0e6, 1600.0);
    expect(adv.deliveredThermalDeficitJ > 0.0,
           "advanceSlabPath computes positive thermal enthalpy deficit for delivered slab lithosphere",
           adv.deliveredThermalDeficitJ);

    // 2. Slab cooling in projectTectonicFeedbackToMantle is owned by the subducted slab
    //    and stays strictly unchanged when the surface donor cell is mutated afterward (#56 Item 2).
    planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const grid::IcoGrid& g = *p.grid;
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.lithosphereM = 75'000.0;
    std::fill(p.lid.solidLid.begin(), p.lid.solidLid.end(), 75'000.0f);
    std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
    for (int i = 0; i < g.cells; ++i) p.crust.basalt[size_t(i)] = 7'000.0 * g.area[size_t(i)];
    p.tectonics.slabBasalt[0][0] = 6'000.0 * g.area[0];
    // Run one tectonic step so stepSphereTectonics owns and populates slabThermalDeficitJ.
    tectonics::stepTectonics(planet::planetTectonicsContext(p), 1.0e6, {}, nullptr);
    expect(p.tectonics.slabThermalDeficitJ.size() == size_t(g.cells)
           && p.tectonics.slabThermalDeficitJ[0][0] > 0.0,
           "tectonics::stepTectonics populates slab-owned thermal deficit stock");

    const auto totalSlabPowerW = [&](const std::vector<double>& cooling) {
        const spectral::SpectralBasis& sb = p.mantle.spectralBasis();
        const double dLon = 2.0 * std::numbers::pi / double(sb.nLon);
        const double r2 = geometry::PlanetRadius * geometry::PlanetRadius;
        double sumW = 0.0;
        for (int j = 0; j < sb.nLat; ++j) {
            const double nodeArea = sb.weight[size_t(j)] * dLon * r2;
            for (int i = 0; i < sb.nLon; ++i)
                sumW += cooling[size_t(j * sb.nLon + i)] * nodeArea;
        }
        return sumW;
    };

    std::vector<double> cond, coolingBefore, coolingAfter;
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(p), 50'000.0, cond, coolingBefore);
    const double powerBeforeGW = totalSlabPowerW(coolingBefore) * 1.0e-9;

    // Mutate the surface donor cell destructively (zero lid and zero basalt).
    p.lid.solidLid[0] = 0.0f;
    p.crust.basalt[0] = 0.0;
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(p), 50'000.0, cond, coolingAfter);
    const double powerAfterGW = totalSlabPowerW(coolingAfter) * 1.0e-9;

    expect(powerBeforeGW > 1.0 && coolingAfter == coolingBefore && powerAfterGW == powerBeforeGW,
           "mutating surface donor cell thickness leaves subducted slab cooling strictly unchanged",
           powerAfterGW - powerBeforeGW);
    std::printf("  [SlabThermal] slabCooling=%.2f GW before & %.2f GW after donor mutation\n",
                powerBeforeGW, powerAfterGW);
}

} // namespace

void testSphereVolcanic() {
    checkArcWaterCarbonAndIntrusionSpecies();
    checkMoltenColumnMassAndPressure();
    checkHydroIsostaticClosureAndPublishReadOnly();
    checkSlabThermalStateOwnership();
    checkSlabRollbackAndBackArc();
    checkChamber();
    checkFallStorage();
    const planet::Planet planet = evolvePlanet(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const std::vector<seismology::GeoSite> sites = planet::extractWorldGeoSites(planet);
    const auto vent = std::find_if(sites.begin(), sites.end(), [](const seismology::GeoSite& site) {
        return site.kind == seismology::GeoEventKind::Eruption && !site.submarine;
    });
    expect(vent != sites.end(), "mature planet maps a dry volcanic vent");
    for (const auto& site : sites) {
        if (site.kind != seismology::GeoEventKind::Eruption) continue;
        const auto floor = terrain::sampleTerrain(planet::planetTerrainContext(planet), site.unitDir);
        expect(floor.ground == site.ventElevationM
               && (terrain::waterSurface(floor) > floor.ground) == site.submarine,
               "every atmospheric source starts at the geological surface with correct water classification", floor.ground);
    }
    checkTerrainIntercept(planet, *vent);
    checkAsh(planet, *vent);
}
