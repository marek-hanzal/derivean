#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/service/Workers.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/Impacts.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

void refreshInitialGeoEvents(World& world) {
    const double now = world.instant.seconds;
    world.activeEvents = activeWorldGeoEvents(world.planet, world.geoSites, now);
    world.visibleEruptions.clear();
    volcanism::appendEruptions(world.geoSites, now - volcanism::VolcanicColumnTailSeconds,
                               std::nextafter(now, now + 1.0), world.visibleEruptions);
    if (world.planet.volcanicDeposits) {
        for (auto& event : world.activeEvents)
            if (event.kind == seismology::GeoEventKind::Eruption)
                event.ventElevationM = volcanism::volcanicMouthElevation(world.planet.volcanicDeposits.get(), event);
        for (auto& event : world.visibleEruptions)
            event.ventElevationM = volcanism::volcanicMouthElevation(world.planet.volcanicDeposits.get(), event);
    }
}

void refreshInitialTsunamis(World& world) {
    const double now = world.instant.seconds;
    if (!tsunami::tsunamiCatalogueDue(world.tsunamis, now, false)) return;
    const auto catalog = seismology::recentTsunamiSources(
        world.planet.seed, world.geoSites,
        now + tsunami::TsunamiCatalogueStepSeconds,
        tsunami::TsunamiHistorySeconds + tsunami::TsunamiCatalogueStepSeconds);
    std::vector<tsunami::TsunamiEvent> events;
    events.reserve(catalog.size());
    for (const auto& ev : catalog) events.push_back({ev.id, ev.startSeconds, ev.magnitude, ev.cell});
    tsunami::updateTsunamis(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                            world.planet.topography.elevation, now, events, false);
}

} // namespace

void syncGeologyClock(World& world, double refSeconds) noexcept {
    if (!world.geologyOriginInitialized || world.planet.pendingYears != world.geologySyncedPendingYears) {
        world.geologyOriginSeconds = refSeconds - world.planet.pendingYears * astronomy::JulianYear;
        world.geologySyncedPendingYears = world.planet.pendingYears;
        world.geologyOriginInitialized = true;
        world.stagedGeology.reset();
    }
    if (world.stagedGeology.has_value()
        && (world.stagedGeology->originSeconds != world.geologyOriginSeconds
            || world.stagedGeology->nominalStepYears != world.planet.nextStepYears
            || world.geologyHalted)) {
        world.stagedGeology.reset();
    }
}

double earliestPossibleCommitYears(const Planet& planet, double nominalDtYears) noexcept {
    if (!(nominalDtYears > 0.0)) return 0.0;
    const double minDt = std::max(1.0e-6, planet.geologyPolicy.minDtYears);
    const int maxHalvings = std::max(0, planet.geologyPolicy.maxRetryHalvings);
    double dt = nominalDtYears;
    for (int i = 0; i < maxHalvings; ++i) {
        const double half = 0.5 * dt;
        if (half < minDt) break;
        dt = half;
    }
    return dt;
}

void stepWorldWeather(weather::SpectralAir& air, const Planet& planet,
                      const std::vector<seismology::GeoSite>& geoSites,
                      const astronomy::Instant& instant, double dtSeconds,
                      core::Workers* workers,
                      const volcanism::VolcanicFlowState* flowState) {
    volcanism::advanceVolcanicForcing(air, planetVolcanicAshContext(planet, flowState), geoSites, instant.seconds, dtSeconds);
    impacts::injectImpactEjectaDustForWindow(air, planetImpactView(planet), instant.seconds, dtSeconds);
    weather::stepSpectralAir(air, planetSpectralAirContext(planet), instant, dtSeconds, workers);
}

World makeStandardWorld(uint64_t seed, double ageYears, int spectralT, core::Workers* workers) {
    return makeWorld(evolveStandardPlanet(seed, ageYears, workers), ageYears, spectralT, workers);
}

World makeWorld(uint64_t seed, double ageYears, grid::PlanetaryGridSpec gridSpec, int spectralT, core::Workers* workers) {
    return makeWorld(evolvePlanet(seed, ageYears, gridSpec, workers), ageYears, spectralT, workers);
}

World makeWorld(Planet geology, double ageYears, int spectralT, core::Workers* workers) {
    World world;
    world.planet = std::move(geology);
    volcanism::seedVolcanicFlowDeposits(world.volcanicFlows, world.planet.volcanicDeposits);
    world.geoSites = extractWorldGeoSites(world.planet);
    world.air = weather::makeSpectralAir(planetSpectralAirContext(world.planet), spectralT);
    world.instant = astronomy::Instant{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = ageYears};
    world.air.timeSeconds = world.instant.seconds;
    world.sky = astronomy::skyAt(world.instant);
    world.geologyRevision = 1;
    world.volcanicFlows.initialized = true;
    world.volcanicFlows.solvedSeconds = world.instant.seconds;
    world.volcanicFlows.geologyRevision = world.geologyRevision;
    // 3-day nonlinear T42 spin-up in CFL-safe 2-hour steps rolls moisture & vorticity into organic cyclone spirals.
    for (int s = 0; s < 36; ++s) {
        advanceWorldVolcanicFlows(world, world.instant.seconds + 2.0 * 3600.0, 4096);
        stepWorldWeather(world.air, world.planet, world.geoSites, world.instant, 2.0 * 3600.0, workers, &world.volcanicFlows);
        world.instant.seconds += 2.0 * 3600.0;
    }
    // Couple live baroclinic SpectralAir winds directly back into ocean gyres, upwelling, SST & climate precipitation.
    if (world.planet.ocean.surfaceWater > 0.0) {
        { auto cctx = planetClimateContext(world.planet); weather::finalizeClimate(cctx, &world.air, workers, 36.0 * 2.0 * 3600.0); }
        tectonics::updateCrustGeotherm(planetCrustGeothermInput(world.planet), workers);
        weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
    }
    world.air.timeSeconds = world.instant.seconds;
    world.geologyOriginSeconds = world.instant.seconds - world.planet.pendingYears * astronomy::JulianYear;
    world.geologySyncedPendingYears = world.planet.pendingYears;
    world.geologyOriginInitialized = true;
    world.previousGeologyTimeYears = world.planet.time;
    world.snapshotRevision = 1;
    world.sky = astronomy::skyAt(world.instant);
    refreshInitialGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(planetImpactView(world.planet), world.instant.seconds);
    refreshInitialTsunamis(world);
    applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision));
    return world;
}

void resetGeologyHalt(World& world) noexcept {
    world.geologyHalted = false;
    world.geologyHaltReason = GeologyFailureReason::None;
    world.stagedGeology.reset();
    // Rebase geological origin to current atmosphere/calendar time so resumed geology
    // commits strictly at or after already-stepped weather (never retroactively).
    const double rebaseSec = std::max(world.air.timeSeconds, world.instant.seconds);
    world.geologyOriginSeconds = rebaseSec;
    world.planet.pendingYears = 0.0;
    world.geologySyncedPendingYears = 0.0;
    world.geologyOriginInitialized = true;
}

double nextGeologyCommitSeconds(World& world, double horizonSeconds) {
    if (world.geologyHalted || !std::isfinite(horizonSeconds)) return std::numeric_limits<double>::infinity();
    const double target = std::max(world.instant.seconds, horizonSeconds);
    syncGeologyClock(world, world.instant.seconds);
    if (world.stagedGeology.has_value()) {
        const double commitSec = world.stagedGeology->actualCommitSeconds;
        return commitSec <= target ? commitSec : std::numeric_limits<double>::infinity();
    }
    const double targetYears = world.planet.time
        + std::max(0.0, (target - world.geologyOriginSeconds) / astronomy::JulianYear);
    const double nextStepYears = ensureNextGeologyStepYears(world.planet, targetYears, nullptr);
    if (nextStepYears <= 0.0) return std::numeric_limits<double>::infinity();
    const double commitSec = world.geologyOriginSeconds + nextStepYears * astronomy::JulianYear;
    return commitSec <= target ? commitSec : std::numeric_limits<double>::infinity();
}

double safeAsyncWeatherHorizonSeconds(World& world, double horizonSeconds) {
    if (world.geologyHalted || !std::isfinite(horizonSeconds)) return std::numeric_limits<double>::infinity();
    const double target = std::max(world.instant.seconds, horizonSeconds);
    syncGeologyClock(world, world.instant.seconds);
    if (world.stagedGeology.has_value()) {
        return world.stagedGeology->actualCommitSeconds;
    }
    double nextStepYears = world.planet.nextStepYears;
    if (!(nextStepYears > 0.0)) {
        const double elapsedYears = std::max(0.0, (target - world.geologyOriginSeconds) / astronomy::JulianYear);
        const int halvings = std::clamp(world.planet.geologyPolicy.maxRetryHalvings, 0, 10);
        const double probeYears = world.planet.time + elapsedYears * double(1ULL << halvings);
        nextStepYears = ensureNextGeologyStepYears(world.planet, probeYears, nullptr);
    }
    if (!(nextStepYears > 0.0)) return std::numeric_limits<double>::infinity();
    return world.geologyOriginSeconds + earliestPossibleCommitYears(world.planet, nextStepYears) * astronomy::JulianYear;
}

double stagedGeologyCommitSeconds(const World& world) noexcept {
    return world.stagedGeology.has_value()
        ? world.stagedGeology->actualCommitSeconds
        : std::numeric_limits<double>::infinity();
}

bool geologyCommitDueBefore(World& world, double calendarSeconds) {
    if (world.geologyHalted || !std::isfinite(calendarSeconds)) return false;
    const double target = std::max(world.instant.seconds, calendarSeconds);
    syncGeologyClock(world, world.instant.seconds);
    if (world.stagedGeology.has_value()) {
        return world.stagedGeology->actualCommitSeconds <= target;
    }
    return safeAsyncWeatherHorizonSeconds(world, target) <= target;
}

} // namespace derivean::planet
