#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/ArcWedge.hpp"
#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereRheology.hpp"
#include "sphere/fn/SphereSlabPath.hpp"
#include "sphere/fn/VolcanicAsh.hpp"
#include "sphere/fn/VolcanicSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <numeric>

using namespace derivean::sim;

namespace {

void expect(bool condition, const char* message, double value = 0.0) {
    if (condition) return;
    std::fprintf(stderr, "SphereVolcanic FAILED: %s (%.12g)\n", message, value);
    std::exit(1);
}

std::vector<GeoEvent> eruptions(const GeoSite& site, double from, double to) {
    std::vector<GeoEvent> events;
    appendEruptions(std::span{&site, 1}, from, to, events);
    return events;
}

void checkChamber() {
    GeoSite chamber{.unitDir = {1.0, 0.0, 0.0}, .kind = GeoEventKind::Eruption,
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
    expect(!volcanicForecast(chamber, 0.0) && eruptions(chamber, 0.0, 1e15).empty(),
           "slow recharge may leave a chamber outside the live eruption calendar");
    chamber.silicic = true;
    chamber.chamberM3 *= 20.0;
    chamber.magmaSupplyM3S = 1'000.0;
    const auto larger = eruptions(chamber, 0.0, 120'000.0);
    expect(!larger.empty(), "large silicic chamber must reach its threshold");
    const double shortColumn = plinianColumnOf(first).heightM;
    const double tallColumn = plinianColumnOf(larger.front()).heightM;
    expect(larger.front().energyJoules > first.energyJoules * 50.0 && tallColumn > shortColumn * 3.0,
           "higher release energy drives a larger mass flux and higher column", tallColumn / shortColumn);
    const auto summary = summarizeGeoEvents(larger, chamber.unitDir);
    expect(summary.activeEruptions == 1 && summary.nearestEruptionKm == 0.0,
           "geo summary reports a source at its actual position");
    std::printf("  [Volcano] %.2f km mafic and %.2f km silicic columns, opening energies %.2g and %.2g J\n",
                shortColumn / 1e3, tallColumn / 1e3, first.energyJoules, larger.front().energyJoules);
}

void checkAsh(const SpherePlanet& planet, GeoSite vent) {
    SpectralAir dry = makeSpectralAir(planet, 8);
    dry.storms.clear();
    std::fill(dry.eastWind.begin(), dry.eastWind.end(), 16.0);
    std::fill(dry.northWind.begin(), dry.northWind.end(), 0.0);
    std::fill(dry.precipitation.begin(), dry.precipitation.end(), 0.0);
    SpectralAir wet = dry;
    std::fill(wet.precipitation.begin(), wet.precipitation.end(), 12e-3 / 3600.0);
    vent.chamberBirthSeconds = 0.0;
    vent.chamberM3 = 20e9;
    vent.magmaSupplyM3S = 10'000.0;
    vent.silicic = true;
    const auto events = eruptions(vent, 0.0, 20'000.0);
    expect(events.size() == 1, "one eruption overlaps the proof interval");
    const GeoEvent& event = events.front();
    const double onset = event.startSeconds;
    const auto young = volcanicPlumeAt(dry, event, onset + 45.0);
    const auto mature = volcanicPlumeAt(dry, event, onset + 1800.0);
    expect(young.heightM > 0.0 && mature.heightM > young.heightM && mature.umbrellaRadiusM > young.umbrellaRadiusM
           && mature.ashAloftKg > young.ashAloftKg && mature.umbrellaOpticalDepth > 0.0,
           "young column rises then grows an ash-fed umbrella", mature.umbrellaRadiusM);
    const auto tail = volcanicPlumeAt(dry, event, onset + event.durationSec + VolcanicColumnTailSeconds * 0.5);
    expect(tail.riseBaseM > 0.0 && tail.ashAloftKg > 0.0 && tail.heatWatts == 0.0
           && tail.feedFraction > 0.0 && tail.feedFraction < 1.0,
           "the remaining ash detaches and fades after the chamber stops feeding it");
    const auto ambient = sampleAmbientSpectralAir(dry, vent.unitDir, vent.ventElevationM - dry.volcanic.datumM);
    const auto heated = sampleSpectralAirAt(dry, vent.unitDir, vent.ventElevationM - dry.volcanic.datumM, events, onset + 45.0);
    expect(heated.temperature > ambient.temperature + 10.0 && heated.humidity >= ambient.humidity,
           "the erupting vent heats and moistens its immediate atmosphere", heated.temperature - ambient.temperature);
    const double earlyShadow = volcanicSunTransmissionAt(dry, events, mature.umbrellaCentre, vent.ventElevationM,
                                                          mature.umbrellaCentre, onset + 1800.0);
    expect(earlyShadow < 0.8 && dry.volcanic.puffs.empty(), "the attached ash umbrella shades the surface before weather catch-up", earlyShadow);

    const std::array one{vent};
    const double from = onset - 300.0, end = onset + 7200.0;
    for (double start = from; start < end; start += WeatherStepSeconds) {
        const double dt = std::min(WeatherStepSeconds, end - start);
        advanceVolcanicForcing(dry, planet, one, start, dt);
        advanceVolcanicForcing(wet, planet, one, start, dt);
    }
    expect(wet.volcanic.fallenKg > dry.volcanic.fallenKg, "rain increases fallout and removes airborne mass");
    const auto mass = [](const SpectralAir& air) {
        return std::accumulate(air.volcanic.puffs.begin(), air.volcanic.puffs.end(), air.volcanic.fallenKg,
                               [](double sum, const VolcanicAshPuff& puff) { return sum + puff.massKg; });
    };
    const double want = event.ashRateKgS * 7200.0;
    expect(std::abs(dry.volcanic.emittedKg - want) < want * 1e-12, "ash injected from exact interval overlap", dry.volcanic.emittedKg);
    expect(std::abs(mass(dry) - want) < want * 1e-12 && std::abs(mass(wet) - want) < want * 1e-12,
           "ash mass is conserved through dry settling and wet washout");
    const auto cloud = volcanicAshCloudAt(dry, vent.unitDir);
    const auto frame = geographicFrame(vent.unitDir);
    const double drift = dot((cloud.unitDir - vent.unitDir) * PlanetRadius, frame.first);
    expect(cloud.source == event.id && drift > 1'000.0, "wind advects ash downwind from its source", drift);
    expect(sampleVolcanicAir(dry, cloud.unitDir, 0.0).opticalDepth > 0.01
           && sampleVolcanicAir(dry, vent.unitDir * -1.0, 0.0).opticalDepth == 0.0,
           "carried ash dims the sun downwind and leaves the antipode clean");
    double fallout = 0.0;
    for (int y = -8; y <= 8; ++y) for (int x = 0; x <= 20; ++x) {
        const Vec3 loc = normalized(vent.unitDir + (frame.first * x + frame.second * y) * (1000.0 / PlanetRadius));
        fallout = std::max(fallout, volcanicAshFallAt(dry, loc));
    }
    expect(fallout > 1.0 && volcanicAshFallAt(dry, vent.unitDir * -1.0) == 0.0 && dry.volcanic.fallRevision > 0,
           "ashfall is cumulative, spatially localized and available to the voxel engine", fallout);

    advanceVolcanicForcing(dry, planet, {}, end + event.durationSec, 900.0);
    expect(volcanicAshCloudAt(dry, vent.unitDir).source == event.id && dry.volcanic.sources.empty(),
           "ash cloud persists after the vent stops emitting");
    std::printf("  [Volcano] %.3g kg emitted, %.3g kg fell dry and %.3g kg fell wet, %.1f km east, %.1f kg/m² peak within 20 km\n",
                want, dry.volcanic.fallenKg, wet.volcanic.fallenKg, drift / 1000.0, fallout);
}

void checkFallStorage() {
    SpectralAir deposited;
    const Vec3 centre{1.0, 0.0, 0.0};
    recordVolcanicFall(deposited.volcanic, centre, 900.0, 2'000.0);
    const SpectralAir oldSnapshot = deposited;
    const double oldDose = volcanicAshFallAt(oldSnapshot, centre);
    const auto pageCount = [](const VolcanicAir& volcanic) {
        size_t count = 0;
        for (const auto& level : volcanic.fall)
            if (level) count += level->pages.size();
        return count;
    };
    const size_t pages = pageCount(deposited.volcanic);
    expect(pages > 0 && deposited.volcanic.fall == oldSnapshot.volcanic.fall,
           "snapshot copies share fall pages until a later write");
    for (int i = 0; i < 512; ++i) recordVolcanicFall(deposited.volcanic, centre, 900.0, 2'000.0);
    expect(pageCount(deposited.volcanic) == pages && volcanicAshFallAt(oldSnapshot, centre) == oldDose
           && std::abs(volcanicAshFallAt(deposited, centre) / oldDose - 513.0) < 1e-10,
           "repeated fallout adds monotonic dose without retaining per-puff history or mutating old snapshots");
    const auto west = normalized(Vec3{1.0, -0.01 / PlanetRadius, 0.0});
    const auto east = normalized(Vec3{1.0, 0.01 / PlanetRadius, 0.0});
    expect(std::abs(volcanicAshFallAt(deposited, west) - volcanicAshFallAt(deposited, east)) < 1e-8,
           "fallout is continuous across zero longitude");
    std::printf("  [Volcano] 513 repeated deposits retained the same %zu pages\n", pages);
}

void checkTerrainIntercept(const SpherePlanet& planet, const GeoSite& vent) {
    SpectralAir overCrater = makeSpectralAir(planet, 8);
    overCrater.storms.clear();
    std::fill(overCrater.eastWind.begin(), overCrater.eastWind.end(), 0.0);
    std::fill(overCrater.northWind.begin(), overCrater.northWind.end(), 0.0);
    std::fill(overCrater.precipitation.begin(), overCrater.precipitation.end(), 0.0);
    overCrater.volcanic.puffs.push_back({vent.unitDir, vent.ventElevationM + 30.0, 220.0, 2000.0, 1, 0});
    auto flatAir = overCrater;
    auto lowerRock = planet;
    for (auto& height : lowerRock.elevation) height -= 1000.0f;
    lowerRock.surfaceWater = 0.0;
    solveSphereSeaLevel(lowerRock, false);
    advanceVolcanicForcing(overCrater, planet, {}, 0.0, 10.0);
    advanceVolcanicForcing(flatAir, lowerRock, {}, 0.0, 10.0);
    expect(overCrater.volcanic.puffs.empty() && overCrater.volcanic.fallenKg == 2000.0
           && flatAir.volcanic.fallenKg == 0.0 && flatAir.volcanic.puffs.size() == 1,
           "settling particles are intercepted by the actual surface and stay airborne over lower ground");
}

void checkSlabRollbackAndBackArc() {
    // 1. Unit kinematics: old dense Mariana slab vs young warm buoyant Andean slab and
    //    upper-plate motion control (Lallemand et al. 2005; Heuret & Lallemand 2005;
    //    Schellart et al. 2007, 2008; Funiciello et al. 2008; Syracuse & Abers 2006).
    constexpr double DegPerRad = 180.0 / std::numbers::pi;
    const SlabDynamics mariana = computeSlabDynamics({90'000.0, 35'000.0, 3.6e6, 0.0, 0.04, 1.0});
    const SlabDynamics andeanYoung = computeSlabDynamics({25'000.0, 10'000.0, -0.5e6, 0.0, 0.04, 1.0});
    const SlabDynamics retreatingUpper = computeSlabDynamics({70'000.0, 26'000.0, 2.3e6, -0.02, 0.05, 1.0});
    const SlabDynamics advancingUpper = computeSlabDynamics({70'000.0, 26'000.0, 2.3e6, +0.03, 0.05, 1.0});

    expect(mariana.dipRad * DegPerRad > 55.0 && mariana.dipRad <= SlabMaxDipRad,
           "old 90 km dense oceanic slab steepens into Mariana dip regime", mariana.dipRad * DegPerRad);
    expect(andeanYoung.dipRad * DegPerRad <= 25.0 && andeanYoung.dipRad >= SlabMinDipRad,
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
           && slabBendRadiusM(mariana.dipRad) < slabBendRadiusM(andeanYoung.dipRad),
           "dip-dependent arc geometry narrows Mariana forearc and tightens hinge bend radius",
           mariana.arcOffsetM / andeanYoung.arcOffsetM);
    const double marianaSuction = slabTrenchSuctionNPerM(4.0e12, mariana.dipRad, mariana.rollbackPropensity);
    const double youngSuction = slabTrenchSuctionNPerM(4.0e12, andeanYoung.dipRad, andeanYoung.rollbackPropensity);
    expect(marianaSuction > 1.0e12 && marianaSuction <= MaxTrenchSuctionShare * MaxNetSlabPullNPerM
           && youngSuction == 0.0,
           "trench suction is strong and bounded for Mariana rollback and zero for young buoyant slabs",
           marianaSuction);
    const ArcCornerFlow steepWedge = arcCornerFlow(30'000.0, 1.0e9, 1.0e11, mariana.dipRad);
    const ArcCornerFlow shallowWedge = arcCornerFlow(30'000.0, 1.0e9, 1.0e11, andeanYoung.dipRad);
    expect(steepWedge.solidM3 > 0.0 && shallowWedge.solidM3 > 0.0
           && steepWedge.thermalShare > shallowWedge.thermalShare,
           "steep Mariana wedge sustains hotter sub-arc corner flow than shallow Andean wedge",
           steepWedge.thermalShare - shallowWedge.thermalShare);

    // 2. Coupled spherical rheology + crust transport on L4: old dense 90 km oceanic slab
    //    drives overriding back-arc extension & crustal thinning vs young buoyant 25 km
    //    slab driving Andean-style overriding compression, with solver error <= 1.0.
    auto makeMarginPlanet = [](float donorLidM, bool addMaturePull, double donorMantlePushEast) {
        SpherePlanet p = evolveSpherePlanet(42, 0.0, 4);
        const IcoGrid& g = *p.grid;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = ReferenceMantleKelvin;
        p.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.surfaceWater = 0.8 * p.ledger.waterInventory;
        std::fill(p.magmaShare.begin(), p.magmaShare.end(), 0.0f);
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
        std::fill(p.mantle.velEast.begin(), p.mantle.velEast.end(), 0.0);
        std::fill(p.mantle.velNorth.begin(), p.mantle.velNorth.end(), 0.0);
        p.tectonics.damage.assign(size_t(g.cells), 0.0f);
        p.tectonics.slabPullMass.assign(size_t(g.cells), {});
        p.elevation.assign(size_t(g.cells), -3500.0f);
        p.seaLevel = 0.0;
        p.oceanWet.assign(size_t(g.cells), 1);
        p.marineCellM3.assign(size_t(g.cells), 3500.0 * g.area[0]);
        constexpr double RidgeLon = 2.0 * std::numbers::pi / 3.0;
        for (int i = 0; i < g.cells; ++i) {
            const Vec3 c = g.centre[size_t(i)];
            const double lon = std::atan2(c.y, c.x);
            const double area = g.area[size_t(i)];
            if (lon > 0.0 && lon < RidgeLon) {
                p.solidLid[size_t(i)] = donorLidM;
                p.basalt[size_t(i)] = 7'000.0 * area;
                p.felsic[size_t(i)] = 0.0;
            } else {
                // Overriding plate: warm arc/back-arc margin (lon in [-0.45, 0]) backed by
                // thicker stable continental/oceanic interior behind lon < -0.45.
                const bool inBackArc = (lon <= 0.0 && lon > -0.45 && std::abs(c.z) <= 0.70);
                p.solidLid[size_t(i)] = inBackArc ? 40'000.0f : 90'000.0f;
                p.basalt[size_t(i)] = 7'000.0 * area;
                p.felsic[size_t(i)] = inBackArc ? 25'000.0 * area : 35'000.0 * area;
                if (inBackArc) {
                    p.elevation[size_t(i)] = 200.0f;
                    p.oceanWet[size_t(i)] = 0;
                    p.marineCellM3[size_t(i)] = 0.0;
                }
            }
            if (std::abs(c.z) > 0.78) p.tectonics.damage[size_t(i)] = 0.92f;
            if (std::abs(lon - RidgeLon) < 0.12 && std::abs(c.z) <= 0.80) {
                p.solidLid[size_t(i)] = 12'000.0f;
                p.tectonics.damage[size_t(i)] = 0.95f;
            }
            if (addMaturePull && lon > 0.0 && lon < RidgeLon - 0.14 && std::abs(c.z) <= 0.70) {
                for (int k = 0; k < g.degree[i]; ++k) {
                    const int nb = g.neighbors[i][k];
                    const double nLon = std::atan2(g.centre[size_t(nb)].y, g.centre[size_t(nb)].x);
                    if (nLon <= 0.0 && nLon > -0.4) {
                        const double edgeLen = g.edges[size_t(g.cellEdges[i][k])].length;
                        p.tectonics.slabPullMass[size_t(i)][k] = 4.2e12 * edgeLen / (SlabStressGuideEfficiency * Gravity);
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
        p.ledger.initialFelsic = std::accumulate(p.felsic.begin(), p.felsic.end(), 0.0);
        p.ledger.initialBasalt = std::accumulate(p.basalt.begin(), p.basalt.end(), 0.0) + p.ledger.interiorBasalt;
        return p;
    };

    SpherePlanet rollbackPlanet = makeMarginPlanet(90'000.0f, true, 0.0);
    SpherePlanet rollbackParallel = rollbackPlanet;
    SpherePlanet andeanPlanet = makeMarginPlanet(25'000.0f, false, -0.08);
    const IcoGrid& g4 = *rollbackPlanet.grid;
    std::vector<int> backArcCells;
    for (int i = 0; i < g4.cells; ++i) {
        const Vec3 c = g4.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        if (lon < -0.08 && lon > -0.42 && std::abs(c.z) < 0.55) backArcCells.push_back(i);
    }
    expect(backArcCells.size() >= 10, "L4 margin has a well-resolved back-arc strip", double(backArcCells.size()));

    Workers workers(4);
    double preBackArcFelsic = 0.0;
    for (int i : backArcCells) preBackArcFelsic += rollbackPlanet.felsic[size_t(i)];
    for (int step = 0; step < 3; ++step) {
        const LidFlow rbFlow = solveSphereRheology(rollbackPlanet, 1.0e6, {}, nullptr);
        const LidFlow rbParFlow = solveSphereRheology(rollbackParallel, 1.0e6, {}, &workers);
        expect(rollbackPlanet.tectonics.lastSolveConverged && rollbackPlanet.tectonics.lastForceError <= 1.0,
               "Mariana rollback rheology converges strictly", rollbackPlanet.tectonics.lastForceError);
        bool velSame = rollbackPlanet.velocity.size() == rollbackParallel.velocity.size();
        for (size_t vi = 0; velSame && vi < rollbackPlanet.velocity.size(); ++vi) {
            const Vec3 a = rollbackPlanet.velocity[vi], b = rollbackParallel.velocity[vi];
            velSame = (a.x == b.x && a.y == b.y && a.z == b.z);
        }
        expect(velSame && rollbackPlanet.divergence == rollbackParallel.divergence
               && rbFlow.flux == rbParFlow.flux,
               "trench-suction rheology is bit-identical between serial and parallel execution");
        moveSphereCrust(rollbackPlanet, rbFlow.flux, 1.0e6, nullptr);
        moveSphereCrust(rollbackParallel, rbParFlow.flux, 1.0e6, &workers);

        solveSphereRheology(andeanPlanet, 1.0e6, {}, nullptr);
        expect(andeanPlanet.tectonics.lastSolveConverged && andeanPlanet.tectonics.lastForceError <= 1.0,
               "Andean compression rheology converges strictly", andeanPlanet.tectonics.lastForceError);
    }
    double rbMeanDiv = 0.0, andeanMeanDiv = 0.0, postBackArcFelsic = 0.0;
    for (int i : backArcCells) {
        rbMeanDiv += double(rollbackPlanet.divergence[size_t(i)]);
        andeanMeanDiv += double(andeanPlanet.divergence[size_t(i)]);
        postBackArcFelsic += rollbackPlanet.felsic[size_t(i)];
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
        SpherePlanet p = evolveSpherePlanet(42, 0.0, 5);
        const IcoGrid& g = *p.grid;
        const int edgeIndex = g.cellEdges[0][0];
        const int over = g.neighbors[0][0];
        const auto& edge = g.edges[size_t(edgeIndex)];
        const Vec3 toward = edge.normal * (edge.left == 0 ? 1.0 : -1.0);
        p.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = ReferenceMantleKelvin;
        p.solidLid[0] = donorLidM;
        p.solidLid[size_t(over)] = 45'000.0f;
        p.magmaShare[0] = p.magmaShare[size_t(over)] = 0.0f;
        const double basalt = 7'000.0 * g.area[0];
        p.basalt[0] = basalt;
        p.basalt[size_t(over)] = 7'000.0 * g.area[size_t(over)];
        p.felsic[size_t(over)] = 25'000.0 * g.area[size_t(over)];
        p.ledger.interiorBasalt -= basalt + p.basalt[size_t(over)];
        p.ledger.initialFelsic += p.felsic[size_t(over)];
        p.alteredCrust.resize(size_t(g.cells));
        const double boundWater = 30.0 * g.area[0];
        p.alteredCrust[0] = {0.5 * boundWater, 0.5 * boundWater, 0.0};
        p.ledger.dissolvedWater = p.ledger.trappedWater = 0.0;
        p.ledger.boundWater = boundWater;
        const double carbonate = 0.01 * std::min(p.carbon.mantleMol, p.carbon.silicateCalciumMol);
        p.carbon.mantleMol -= carbonate;
        p.carbon.silicateCalciumMol -= carbonate;
        p.carbon.carbonateMol = carbonate;
        p.velocity[0] = toward * 0.04;
        std::vector<double> compression(g.edges.size(), 0.0);
        compression[size_t(edgeIndex)] = 5.0e13;

        std::vector<ArcSupply> totalArc(size_t(g.cells));
        double recordedDip = 0.0, recordedRollback = 0.0;
        bool delivered = false;
        for (int step = 0; step < 16 && !delivered; ++step) {
            const auto arc = subductSphereCrust(p, 0.75e6, nullptr, compression);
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
            expect(budgetError(p) < 1.0e-12 && waterBudgetError(p) < 1.0e-12
                   && carbonBudgetError(p) < 1.0e-12 && calciumBudgetError(p) < 1.0e-12,
                   "dynamic-dip subduction preserves rock, water, carbon, and calcium budgets to < 1e-12");
        }
        expect(delivered, "slab reaches 100 km arc depth and delivers fluid/corner flow");
        Vec3 centroid{};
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
        const double offsetM = PlanetRadius * std::asin(std::clamp(dot(normalized(centroid), toward), -1.0, 1.0));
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

} // namespace

void testSphereVolcanic() {
    checkSlabRollbackAndBackArc();
    checkChamber();
    checkFallStorage();
    const SpherePlanet planet = evolveSpherePlanet(42, 4.6e9, 4);
    const std::vector<GeoSite> sites = extractGeoSites(planet);
    const auto vent = std::find_if(sites.begin(), sites.end(), [](const GeoSite& site) {
        return site.kind == GeoEventKind::Eruption && !site.submarine;
    });
    expect(vent != sites.end(), "mature planet maps a dry volcanic vent");
    for (const auto& site : sites) {
        if (site.kind != GeoEventKind::Eruption) continue;
        const auto floor = sampleSphereTerrain(planet, site.unitDir);
        expect(floor.ground == site.ventElevationM
               && (sphereWaterSurface(floor) > floor.ground) == site.submarine,
               "every atmospheric source starts at the geological surface with correct water classification", floor.ground);
    }
    checkTerrainIntercept(planet, *vent);
    checkAsh(planet, *vent);
}
