#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/VolcanicAsh.hpp"
#include "sphere/fn/VolcanicSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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

} // namespace

void testSphereVolcanic() {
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
