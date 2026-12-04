#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/Impacts.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "planet/fn/Planet.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "tectonics/fn/Crust.hpp"
#include "terrain/fn/Terrain.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

void refreshGeoEvents(World& world) {
    const double now = world.instant.seconds;
    world.activeEvents = activeWorldGeoEvents(world.planet, world.geoSites, now);
    world.visibleEruptions.clear();
    volcanism::appendEruptions(world.geoSites, now - volcanism::VolcanicColumnTailSeconds, std::nextafter(now, now + 1.0), world.visibleEruptions);
    if (world.planet.volcanicDeposits) {
        for (auto& event : world.activeEvents)
            if (event.kind == seismology::GeoEventKind::Eruption) event.ventElevationM = volcanism::volcanicMouthElevation(world.planet.volcanicDeposits.get(), event);
        for (auto& event : world.visibleEruptions) event.ventElevationM = volcanism::volcanicMouthElevation(world.planet.volcanicDeposits.get(), event);
    }
}

void refreshTsunamis(World& world, bool bathymetryChanged = false) {
    const double now = world.instant.seconds;
    if (!tsunami::tsunamiCatalogueDue(world.tsunamis, now, bathymetryChanged)) return;
    const auto catalog = seismology::recentTsunamiSources(
        world.planet.seed, world.geoSites,
        now + tsunami::TsunamiCatalogueStepSeconds,
        tsunami::TsunamiHistorySeconds + tsunami::TsunamiCatalogueStepSeconds);
    std::vector<tsunami::TsunamiEvent> events;
    events.reserve(catalog.size());
    for (const auto& ev : catalog) events.push_back({ev.id, ev.startSeconds, ev.magnitude, ev.cell});
    tsunami::updateTsunamis(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                            world.planet.topography.elevation, now, events, bathymetryChanged);
}

} // namespace

World makeWorld(uint64_t seed, double ageYears, int icoLevel, int spectralT, core::Workers* workers) {
    return makeWorld(evolvePlanet(seed, ageYears, icoLevel, workers), ageYears, spectralT, workers);
}

World makeWorld(Planet geology, double ageYears, int spectralT, core::Workers* workers) {
    World world;
    world.planet = std::move(geology);
    world.geoSites = extractWorldGeoSites(world.planet);
    world.air = weather::makeSpectralAir(planetSpectralAirContext(world.planet), spectralT);
    world.instant = astronomy::Instant{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = ageYears};
    world.air.timeSeconds = world.instant.seconds;
    world.sky = astronomy::skyAt(world.instant);
    world.volcanicFlows.initialized = true;
    world.volcanicFlows.solvedSeconds = world.instant.seconds;
    // 3-day nonlinear T42 spin-up in CFL-safe 2-hour steps rolls moisture & vorticity into organic cyclone spirals.
    for (int s = 0; s < 36; ++s) {
        volcanism::advanceVolcanicForcing(world.air, planetVolcanicAshContext(world.planet), world.geoSites, world.instant.seconds, 2.0 * 3600.0);
        advanceWorldVolcanicFlows(world, world.instant.seconds + 2.0 * 3600.0, 4096);
        impacts::injectImpactEjectaDustForWindow(world.air, planetImpactView(world.planet), world.instant.seconds, 2.0 * 3600.0);
        weather::stepSpectralAir(world.air, planetSpectralAirContext(world.planet), world.instant, 2.0 * 3600.0, workers);
        world.instant.seconds += 2.0 * 3600.0;
    }
    // Couple live baroclinic SpectralAir winds directly back into ocean gyres, upwelling, SST & climate precipitation.
    if (world.planet.ocean.surfaceWater > 0.0) {
        { auto cctx = planetClimateContext(world.planet); weather::finalizeClimate(cctx, &world.air, workers); }
        tectonics::updateCrustGeotherm(planetCrustGeothermInput(world.planet), workers);
        weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
    }
    world.air.timeSeconds = world.instant.seconds;
    world.sky = astronomy::skyAt(world.instant);
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(planetImpactView(world.planet), world.instant.seconds);
    refreshTsunamis(world);
    return world;
}

bool advanceWorld(World& world, double calendarSeconds, int maxAirSteps) {
    if (!std::isfinite(calendarSeconds)) return false;
    constexpr double SecondsPerYear = astronomy::JulianYear;
    const double prev = world.instant.seconds;
    const double target = std::max(prev, calendarSeconds);
    world.instant.seconds = target;
    world.sky = astronomy::skyAt(world.instant);
    bool geologyChanged = false;
    const double dtYears = (target - prev) / SecondsPerYear;
    if (dtYears > 0.0 && stepPlanet(world.planet, dtYears)) {
        weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
        world.geoSites = extractWorldGeoSites(world.planet);
        geologyChanged = true;
    }
    // Every path to the same calendar time consumes the same complete weather intervals.
    // Leave partial intervals and any catch-up beyond this call's budget on the calendar.
    const int limit = std::max(0, maxAirSteps);
    for (int done = 0; done < limit && target - world.air.timeSeconds >= weather::WeatherStepSeconds; ++done) {
        const astronomy::Instant sub{.epoch = world.instant.epoch, .seconds = world.air.timeSeconds, .age = world.instant.age};
        volcanism::advanceVolcanicForcing(world.air, planetVolcanicAshContext(world.planet), world.geoSites, sub.seconds, weather::WeatherStepSeconds);
        impacts::injectImpactEjectaDustForWindow(world.air, planetImpactView(world.planet), sub.seconds, weather::WeatherStepSeconds);
        weather::stepSpectralAir(world.air, planetSpectralAirContext(world.planet), sub, weather::WeatherStepSeconds);
    }
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(planetImpactView(world.planet), world.instant.seconds);
    refreshTsunamis(world, geologyChanged);
    return geologyChanged;
}

geometry::Vec3 findSpawn(const World& world, core::Workers* workers) {
    const Planet& planet = world.planet;
    const grid::IcoGrid& grid = *planet.grid;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0;

    auto evalChunk = [&](int32_t begin, int32_t end) -> std::pair<double, int32_t> {
        double chunkBest = -1e30;
        int32_t chunkIdx = begin;
        for (int32_t c = begin; c < end; ++c) {
            const double lat = std::abs(grid.centre[size_t(c)].z);
            if (!hasOcean) {
                // Hadean magma ocean: spawn over a hot glowing magma field near the equator/mid-latitudes.
                const double magma = double(planet.crust.magmaShare[size_t(c)]);
                const double exposed = 700.0 * petrology::primordialMeltExposure(magma);
                const double score = magma * 1200.0 - std::abs(lat - 0.35) * 400.0 - exposed;
                if (score > chunkBest) chunkBest = score, chunkIdx = c;
                continue;
            }
            const double bed = planet.topography.elevation[size_t(c)];
            if (ocean::marineWetAt(planet.ocean, planet.topography.elevation, size_t(c))) continue;
            double datum = planet.ocean.seaLevel;
            bool nearSea = false;
            double maxDiff = 0;
            const uint8_t deg = grid.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[size_t(c)][k];
                const double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, size_t(nb));
                if (head != ocean::DryWaterLevel && head < bed && (!nearSea || head > datum)) {
                    datum = head;
                    nearSea = true;
                }
                maxDiff = std::max(maxDiff, std::abs(double(planet.topography.elevation[size_t(nb)]) - bed));
            }
            if (bed - datum < -140.0 || bed - datum > 420.0) continue;
            int32_t hint = c;
            const terrain::TerrainColumn col = terrain::sampleTerrain(planetTerrainContext(planet), grid.centre[size_t(c)], &hint);
            const double realH = col.ground - datum;
            const double minLandH = planet.tectonics.nucleated ? 8.0 : 1.5;
            if (realH < minLandH || realH > 380.0 || col.slope > 0.32 || terrain::waterSurface(col) > col.ground) continue;
            const double prec = double(planet.climate.precipitation[size_t(c)]);
            const double temp = double(planet.climate.temperature[size_t(c)]);
            const double lush = std::clamp((prec - 0.35) / 0.65, 0.0, 1.0);
            const double mild = core::exact::exp(-core::exact::pow((temp - 289.0) / 14.0, 2.0));
            const double lowBonus = core::exact::exp(-core::exact::pow((realH - 75.0) / 120.0, 2.0));
            const double flatBonus = std::max(0.0, 1.0 - col.slope * 3.0) * 140.0;
            const double score = (nearSea ? 650.0 : 0.0) + std::min(maxDiff, 850.0) * 0.75
                               + lush * 320.0 + mild * 240.0 + lowBonus * 180.0 + flatBonus
                               - std::abs(lat - 0.52) * 700.0;
            if (score > chunkBest) chunkBest = score, chunkIdx = c;
        }
        return {chunkBest, chunkIdx};
    };

    int32_t best = 0;
    double bestScore = -1e30;
    if (workers && grid.cells >= 4096) {
        constexpr int32_t Chunk = 1024;
        const int numChunks = (grid.cells + Chunk - 1) / Chunk;
        std::vector<std::pair<double, int32_t>> results(size_t(numChunks), {-1e30, 0});
        workers->parallelFor(numChunks, [&](int cb, int ce) {
            for (int ch = cb; ch < ce; ++ch) {
                const int32_t start = int32_t(ch) * Chunk;
                const int32_t stop = std::min(grid.cells, start + Chunk);
                results[size_t(ch)] = evalChunk(start, stop);
            }
        }, 1);
        for (const auto& [sc, idx] : results) {
            if (sc > bestScore) bestScore = sc, best = idx;
        }
    } else {
        std::tie(bestScore, best) = evalChunk(0, grid.cells);
    }
    if (bestScore < -1e29 && hasOcean) {
        double bestH = -1e30;
        for (int32_t c = 0; c < grid.cells; ++c) {
            const double h = double(planet.topography.elevation[size_t(c)]) - planet.ocean.seaLevel;
            if (h > bestH) bestH = h, best = c;
        }
    }
    return grid.centre[size_t(best)];
}

} // namespace derivean::planet
