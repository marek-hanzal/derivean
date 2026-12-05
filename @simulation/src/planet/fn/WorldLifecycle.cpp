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

void syncGeologyClock(World& world, double refSeconds) noexcept {
    if (!world.geologyOriginInitialized || world.planet.pendingYears != world.geologySyncedPendingYears) {
        world.geologyOriginSeconds = refSeconds - world.planet.pendingYears * astronomy::JulianYear;
        world.geologySyncedPendingYears = world.planet.pendingYears;
        world.geologyOriginInitialized = true;
    }
}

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

void stepWorldWeather(weather::SpectralAir& air, const Planet& planet,
                      const std::vector<seismology::GeoSite>& geoSites,
                      const astronomy::Instant& instant, double dtSeconds,
                      core::Workers* workers) {
    volcanism::advanceVolcanicForcing(air, planetVolcanicAshContext(planet), geoSites, instant.seconds, dtSeconds);
    impacts::injectImpactEjectaDustForWindow(air, planetImpactView(planet), instant.seconds, dtSeconds);
    weather::stepSpectralAir(air, planetSpectralAirContext(planet), instant, dtSeconds, workers);
}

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
        advanceWorldVolcanicFlows(world, world.instant.seconds + 2.0 * 3600.0, 4096);
        stepWorldWeather(world.air, world.planet, world.geoSites, world.instant, 2.0 * 3600.0, workers);
        world.instant.seconds += 2.0 * 3600.0;
    }
    // Couple live baroclinic SpectralAir winds directly back into ocean gyres, upwelling, SST & climate precipitation.
    if (world.planet.ocean.surfaceWater > 0.0) {
        { auto cctx = planetClimateContext(world.planet); weather::finalizeClimate(cctx, &world.air, workers); }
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
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(planetImpactView(world.planet), world.instant.seconds);
    refreshTsunamis(world);
    applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision));
    return world;
}

void resetGeologyHalt(World& world) noexcept {
    world.geologyHalted = false;
    world.geologyHaltReason = GeologyFailureReason::None;
}

double nextGeologyCommitSeconds(World& world, double horizonSeconds) {
    if (world.geologyHalted || !std::isfinite(horizonSeconds)) return std::numeric_limits<double>::infinity();
    const double target = std::max(world.instant.seconds, horizonSeconds);
    syncGeologyClock(world, world.instant.seconds);
    const double targetYears = world.planet.time
        + std::max(0.0, (target - world.geologyOriginSeconds) / astronomy::JulianYear);
    const double nextStepYears = ensureNextGeologyStepYears(world.planet, targetYears, nullptr);
    if (nextStepYears <= 0.0) return std::numeric_limits<double>::infinity();
    const double commitSec = world.geologyOriginSeconds + nextStepYears * astronomy::JulianYear;
    return commitSec <= target ? commitSec : std::numeric_limits<double>::infinity();
}

bool geologyCommitDueBefore(World& world, double calendarSeconds) {
    return std::isfinite(nextGeologyCommitSeconds(world, calendarSeconds));
}

bool advanceWorld(World& world, double calendarSeconds, int maxAirSteps, core::Workers* workers) {
    if (!std::isfinite(calendarSeconds)) return false;
    constexpr double SecondsPerYear = astronomy::JulianYear;
    const double prev = world.instant.seconds;
    const double target = std::max(prev, calendarSeconds);
    syncGeologyClock(world, prev);
    world.instant.seconds = target;

    const int limit = std::max(0, maxAirSteps);
    int airDone = 0;
    bool geologyChanged = false;
    bool deferredGeology = false;
    bool geologyFailed = false;

    auto stepAirUpTo = [&](double horizonSec) {
        while (airDone < limit && horizonSec - world.air.timeSeconds >= weather::WeatherStepSeconds) {
            const astronomy::Instant sub{
                .epoch = world.instant.epoch,
                .seconds = world.air.timeSeconds,
                .age = world.instant.age};
            stepWorldWeather(world.air, world.planet, world.geoSites, sub, weather::WeatherStepSeconds, workers);
            ++airDone;
        }
    };

    // Split calendar advances cleanly at every geological commit boundary so every pre-commit
    // weather interval evaluates on the pre-commit surface across smooth, jumped, throttled,
    // and live dt/2 retry-halved runs. Stage the geological step first on a trial copy to
    // discover the actual committedDt before advancing pre-commit weather.
    while (!world.geologyHalted) {
        const double savedNextStepYears = world.planet.nextStepYears;
        const double targetYears = world.planet.time
            + std::max(0.0, (target - world.geologyOriginSeconds) / SecondsPerYear);
        const double nextStepYears = ensureNextGeologyStepYears(world.planet, targetYears, workers);
        if (nextStepYears <= 0.0) break;
        const double nominalCommitSec = world.geologyOriginSeconds + nextStepYears * SecondsPerYear;
        if (nominalCommitSec > target) break;

        Planet staged;
        GeologyStepStatus status{};
        const double committedYears = stageSingleGeologyStep(world.planet, staged, status, workers, limit > 0);
        if (committedYears <= 0.0) {
            world.planet.lastGeologyStatus = status;
            world.lastGeologyStatus = status;
            if (!status.committed) {
                world.planet.nextStepYears = savedNextStepYears;
                geologyFailed = true;
                if (status.reason != GeologyFailureReason::Cancelled) {
                    world.geologyHalted = true;
                    world.geologyHaltReason = status.reason;
                }
            }
            break;
        }

        const double actualCommitSec = world.geologyOriginSeconds + committedYears * SecondsPerYear;
        if (limit > 0) {
            stepAirUpTo(actualCommitSec);
            if (actualCommitSec - world.air.timeSeconds >= weather::WeatherStepSeconds) {
                deferredGeology = true;
                break;
            }
        }

        const uint64_t nextRev = world.snapshotRevision + 1;
        StagedSnapshotBlocks stagedBlocks = limit > 0
            ? prepareWorldSnapshotBlocks(staged, nextRev) : StagedSnapshotBlocks{};
        const double prevGeoTime = world.planet.time;
        std::swap(world.planet, staged);
        world.lastGeologyStatus = world.planet.lastGeologyStatus;
        world.previousGeologyTimeYears = prevGeoTime;
        world.geologyOriginSeconds += committedYears * SecondsPerYear;
        world.geologySyncedPendingYears = 0.0;
        world.instant.age = world.planet.time;
        world.snapshotRevision = nextRev;
        if (limit > 0) {
            applyWorldSnapshotBlocks(world, std::move(stagedBlocks));
            weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
            world.geoSites = extractWorldGeoSites(world.planet);
        }
        geologyChanged = true;
    }

    if (geologyChanged && limit == 0) {
        publishSurfaceInternal(world.planet, workers);
        applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(world.planet, world.snapshotRevision));
        weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
        world.geoSites = extractWorldGeoSites(world.planet);
    }

    if (geologyFailed || world.geologyHalted) {
        // Retain last valid committed geology untouched while allowing live weather to continue
        // safely against the committed surface without partial geological mutation.
        if (limit > 0) stepAirUpTo(target);
    } else if (!deferredGeology) {
        world.planet.pendingYears = std::max(0.0, (target - world.geologyOriginSeconds) / SecondsPerYear);
        world.geologySyncedPendingYears = world.planet.pendingYears;
        if (limit > 0) stepAirUpTo(target);
    } else {
        world.planet.pendingYears = world.geologySyncedPendingYears;
    }

    world.sky = astronomy::skyAt(world.instant);
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(planetImpactView(world.planet), world.instant.seconds);
    refreshTsunamis(world, geologyChanged);
    return geologyChanged;
}

} // namespace derivean::planet
