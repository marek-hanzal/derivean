#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/service/Workers.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/Impacts.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

void refreshGeoEvents(World& world) {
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

void refreshTsunamis(World& world, bool bathymetryChanged) {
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
    bool needsSurfacePublish = false;
    double committedDtSecTotal = 0.0;
    Planet lastPreCommit;
    bool hasLastPreCommit = false;

    auto stepAirUpTo = [&](double horizonSec) {
        while (airDone < limit && horizonSec - world.air.timeSeconds >= weather::WeatherStepSeconds) {
            auto flowCtx = planetVolcanicFlowContext(world.planet, world.geologyRevision);
            volcanism::recordVolcanicFlowWeather(world.volcanicFlows, flowCtx, world.geoSites, world.air);
            if (!world.volcanicFlows.initialized) {
                world.volcanicFlows.initialized = true;
                world.volcanicFlows.solvedSeconds = world.air.timeSeconds;
            }
            const double flowTarget = std::min(
                world.air.timeSeconds + weather::WeatherStepSeconds,
                stagedGeologyCommitSeconds(world));
            for (int guard = 0; guard < 16 && !advanceWorldVolcanicFlows(world, flowTarget, 4096).ready; ++guard) {}
            const astronomy::Instant sub{
                .epoch = world.instant.epoch,
                .seconds = world.air.timeSeconds,
                .age = world.instant.age};
            stepWorldWeather(world.air, world.planet, world.geoSites, sub, weather::WeatherStepSeconds, workers, &world.volcanicFlows);
            ++airDone;
        }
    };

    // Split calendar advances cleanly at every geological commit boundary so every pre-commit
    // weather interval evaluates on the pre-commit surface across smooth, jumped, throttled,
    // async, and live dt/2 retry-halved runs. Persist staged geology across maxAirSteps-limited
    // frames so pre-commit weather catches up to the exact discovered commit boundary without
    // discarding or re-running geology at a different dt.
    while (!world.geologyHalted) {
        if (!world.stagedGeology.has_value()) {
            const double savedNextStepYears = world.planet.nextStepYears;
            double nextStepYears = world.planet.nextStepYears;
            if (!(nextStepYears > 0.0)) {
                const double elapsedYears = std::max(0.0, (target - world.geologyOriginSeconds) / SecondsPerYear);
                const int halvings = std::clamp(world.planet.geologyPolicy.maxRetryHalvings, 0, 10);
                const double probeYears = world.planet.time + elapsedYears * double(1ULL << halvings);
                nextStepYears = ensureNextGeologyStepYears(world.planet, probeYears, workers);
            }
            if (!(nextStepYears > 0.0)) break;
            const double earliestSec = world.geologyOriginSeconds
                + earliestPossibleCommitYears(world.planet, nextStepYears) * SecondsPerYear;
            if (earliestSec > target) break;

            StagedGeologyCommit staged{};
            staged.originSeconds = world.geologyOriginSeconds;
            staged.nominalStepYears = nextStepYears;
            staged.volcanicBase = captureStagedVolcanicBaseline(world.planet);
            GeologyStepStatus status{};
            const double committedYears = stageSingleGeologyStep(
                world.planet, staged.stagedPlanet, status, workers, limit > 0);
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
            staged.committedDtYears = committedYears;
            staged.actualCommitSeconds = world.geologyOriginSeconds + committedYears * SecondsPerYear;
            staged.surfacePublished = (limit > 0);
            if (staged.surfacePublished) {
                staged.stagedBlocks = prepareWorldSnapshotBlocks(
                    staged.stagedPlanet, world.snapshotRevision + 1, &world.planet);
            }
            world.stagedGeology = std::move(staged);
        }

        auto& staged = *world.stagedGeology;
        const double actualCommitSec = staged.actualCommitSeconds;
        if (actualCommitSec > target) {
            // Actual commit lies strictly after `target`; retain staged result for future frames.
            break;
        }

        if (limit > 0) {
            stepAirUpTo(actualCommitSec);
            if (actualCommitSec - world.air.timeSeconds >= weather::WeatherStepSeconds) {
                deferredGeology = true;
                break;
            }
        }

        GeologyStepStatus restageFailure{};
        const StagedVolcanicSyncResult syncResult = syncStagedGeologyWithLiveVolcanism(
            world.planet, staged, restageFailure, workers, limit > 0);
        if (syncResult == StagedVolcanicSyncResult::Failed) {
            world.stagedGeology.reset();
            world.planet.lastGeologyStatus = restageFailure;
            world.lastGeologyStatus = restageFailure;
            geologyFailed = true;
            if (restageFailure.reason != GeologyFailureReason::Cancelled) {
                world.geologyHalted = true;
                world.geologyHaltReason = restageFailure.reason;
            }
            break;
        }
        const uint64_t nextRev = world.snapshotRevision + 1;
        if (limit > 0) {
            if (!staged.surfacePublished) {
                publishSurfaceInternal(staged.stagedPlanet, workers, staged.committedDtYears * SecondsPerYear);
                staged.surfacePublished = true;
            }
            if (!staged.stagedBlocks.materialMemory || staged.stagedBlocks.revision != nextRev) {
                staged.stagedBlocks = prepareWorldSnapshotBlocks(staged.stagedPlanet, nextRev, &world.planet);
            }
        }
        const double prevGeoTime = world.planet.time;
        StagedGeologyCommit committing = std::move(*world.stagedGeology);
        world.stagedGeology.reset();
        std::swap(world.planet, committing.stagedPlanet);
        if (limit == 0) {
            lastPreCommit = std::move(committing.stagedPlanet);
            hasLastPreCommit = true;
            if (!committing.surfacePublished) {
                committedDtSecTotal += committing.committedDtYears * SecondsPerYear;
                needsSurfacePublish = true;
            }
        }
        world.lastGeologyStatus = world.planet.lastGeologyStatus;
        world.previousGeologyTimeYears = prevGeoTime;
        world.geologyOriginSeconds += committing.committedDtYears * SecondsPerYear;
        world.geologySyncedPendingYears = 0.0;
        world.instant.age = world.planet.time;
        world.snapshotRevision = nextRev;
        ++world.geologyRevision;
        volcanism::invalidateVolcanicGroundCache(world.volcanicFlows, world.geologyRevision);
        if (limit > 0) {
            applyWorldSnapshotBlocks(world, std::move(committing.stagedBlocks));
            weather::syncSpectralAirSurface(world.air, planetSpectralAirContext(world.planet));
            world.geoSites = extractWorldGeoSites(world.planet);
        }
        geologyChanged = true;
    }

    if (geologyChanged && limit == 0) {
        if (needsSurfacePublish) {
            publishSurfaceInternal(world.planet, workers, committedDtSecTotal);
        }
        applyWorldSnapshotBlocks(world, prepareWorldSnapshotBlocks(
            world.planet, world.snapshotRevision, hasLastPreCommit ? &lastPreCommit : nullptr));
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
