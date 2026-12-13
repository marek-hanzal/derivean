#include "planet-surface/fn/CompletePlanetTick.hpp"

#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/constant/PlayerMotionBudget.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/PlanetPacing.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <exception>
#include <numbers>
#include <utility>

namespace derivean::application {

namespace {
using namespace simulation::time;
using namespace simulation::chronology;

void finishRequest(PlanetSurfaceSessionState& session) {
    session.activeGenerationStepStart.reset();
    session.playerTickPending = false;
    session.computing = session.advancing = false;
}

bool publishPlanetTick(PlanetSurfaceSessionState& session, PlanetStepResult& result) {
    const auto& timeline = session.timeline;
    const auto target = timeline.targetClock;
    const auto& confirmed = session.planetState;
    const auto& map = session.surfaceMap;
    if (!result.candidate || !areSimulationClocksEqual(result.inputClock, timeline.confirmedClock) ||
        !areSimulationClocksEqual(confirmed.clock, timeline.confirmedClock) ||
        !areSimulationClocksEqual(result.target, target) || result.inputMaterials != confirmed.materials ||
        !result.inputTerrain || result.inputTerrain != session.terrain || !result.terrain ||
        !result.terrain->planetaryCells || result.terrain->planetaryCells->grid != confirmed.grid ||
        map.worldRunIdentifier != session.worldRunIdentifier || map.snapshotRevision != session.snapshotRevision ||
        !matchesPlanetGeometry(confirmed, map) ||
        !matchesPlanetSunlight(confirmed, map.solarIrradiance, map.solarEnergy)) {
        return false;
    }
    auto& next = *result.candidate;
    auto& projection = result.surfaceMap;
    if (!areSimulationClocksEqual(next.clock, target) || next.grid != confirmed.grid ||
        next.configuration.seed != confirmed.configuration.seed ||
        projection.worldRunIdentifier != session.worldRunIdentifier ||
        projection.snapshotRevision != session.snapshotRevision + 1 ||
        projection.hydrostaticProfile != map.hydrostaticProfile || !matchesPlanetGeometry(next, projection) ||
        result.terrain->planetaryCells->terrain != projection.inventory->terrain ||
        !matchesPlanetSunlight(next, projection.solarIrradiance, projection.solarEnergy) ||
        (next.incidentSolarEnergy && projection.solarEnergy.durationSeconds !=
                                         computeSimulationClockDifferenceSeconds(target, result.inputClock))) {
        return false;
    }
    // A depth selection made during computation applies to the new inventory. Rebuild only the private slice,
    // before entering the non-throwing commit, so even a failed checkpoint read leaves the current map intact.
    if (projection.volumeDepthMeters != map.volumeDepthMeters &&
        (!render::world::setVolumeDepth(projection, map.volumeDepthMeters) ||
         !matchesPlanetGeometry(next, projection))) {
        return false;
    }

    // Use the camera as it is now, including input received during the computation.
    auto navigation = session.navigation;
    navigation.mapMode = render::world::availableDepthLayer(projection, navigation.mapMode);
    if (navigation.opened) {
        if (!render::world::prepareSupportLayer(projection, navigation.mapMode)) {
            return false;
        }
        if (!navigation.camera.orbitalFlatMapEnabled) {
            navigation.camera.orbitalAzimuthRadians =
                std::remainder(navigation.camera.orbitalAzimuthRadians + next.astronomy.planet.wrappedSpinPhaseRadians -
                                   session.planetState.astronomy.planet.wrappedSpinPhaseRadians,
                               2.0 * std::numbers::pi);
        }
        keepGlobeCameraOutsideMoon(navigation.camera, next.astronomy.moon, next.grid->planetRadiusMeters);
    }
    // The new terrain owns the interval this tick grants. Earlier grants must
    // finish on their own terrain, even if a movement result is already in flight.
    auto explorer = session.explorer;
    auto& history = session.playerTerrainHistory;
    const bool changingTerrain = result.terrain != session.terrain;
    const bool pendingInput = !session.steppingPlayer && hasDuePlayerInput(session.motion, session.playerTargetClock);
    const bool retainTerrain =
        changingTerrain && (!history.empty() || pendingInput ||
                            !areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock));
    if (retainTerrain && history.size() >= playerMotionStepsPerWake) {
        return false;
    }
    if (changingTerrain) {
        engine::surfaceExplorer::reconcileSurfaceSupport(explorer, next.grid->planetRadiusMeters, *session.terrain,
                                                         *result.terrain);
    }
    const bool generating = !isPlanetGenerationComplete(timeline.confirmedClock);
    const bool enteringLivePlay = generating && isPlanetGenerationComplete(target);
    // Prepare the only allocating operation before the nonthrowing commit.
    // Publication is single-threaded. Undo the append if the timeline rejects this tick.
    const bool firstInterval = retainTerrain && history.empty();
    if (retainTerrain) {
        history.push_back({session.playerTargetClock, session.terrain});
    }
    const bool committed = engine::commitSimulationTick(session.timeline, target, [&]() noexcept {
        if (firstInterval) {
            session.playerBeforeTerrainChanges = session.explorer;
        }
        session.playerTargetClock = reservedPlayerClock(session);
        if (session.steppingPlayer) {
            // A paused keyboard jump must not carry into the first interval of the exclusive command.
            session.motion.held = {};
        }
        session.navigation = navigation;
        session.planetState = std::move(next);
        session.explorer = explorer;
        session.terrain = std::move(result.terrain);
        projection.visualRevision = session.nextSurfaceMapRevision++;
        projection.depthReadFailed = map.depthReadFailed;
        session.snapshotRevision = projection.snapshotRevision;
        session.surfaceMap = std::move(projection);
        session.benchmark.lastStepWallMilliseconds = result.computeWallMilliseconds;
        if (generating) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result.computeWallMilliseconds;
        }
        ++session.benchmark.completedStepCount;
    });
    if (!committed && retainTerrain) {
        history.pop_back();
    }
    if (committed && enteringLivePlay) {
        session.runningClock = false;
        pausePlayerClock(session);
    }
    return committed;
}

} // namespace

void rejectPlanetTick(PlanetSurfaceSessionState& session) {
    std::fprintf(stderr, "[surface] Rejected tick at %.17g + %.17g s.\n", session.timeline.targetClock.epochSeconds,
                 session.timeline.targetClock.localSeconds);
    if (session.steppingPlayer) {
        session.motion.inputs.clear();
        session.steppingPlayer = false;
    }
    engine::rejectSimulationTick(session.timeline);
    session.planetWorker->discardPending();
    finishRequest(session);
    session.failed = true;
    session.runningClock = false;
    pausePlayerClock(session);
}

void completePlanetTick(PlanetSurfaceSessionState& session) try {
    auto results = session.planetWorker->takeReady();
    if (!results) {
        return;
    }
    // A view change needs at most one synchronous projection for the admitted tick.
    // Leave further pulses due so the worker can prepare them at the requested depth and layer.
    if (results->size() > 1) {
        const auto& prepared = results->front().surfaceMap;
        const auto mode = session.navigation.mapMode;
        if (prepared.volumeDepthMeters != session.surfaceMap.volumeDepthMeters ||
            (session.navigation.opened && render::world::isSupportLayer(mode) &&
             !render::world::selectPlanetSurfaceMapLayer(prepared, mode))) {
            results->resize(1);
        }
    }
    if (results->empty() || !engine::hasUnfinishedTick(session.timeline) ||
        !publishPlanetTick(session, results->front())) {
        rejectPlanetTick(session);
        return;
    }
    // Each additional candidate consumed the immediately preceding candidate.
    // Admit it only after that predecessor has actually committed.
    for (std::size_t index = 1; index < results->size() && session.runningClock; ++index) {
        auto& step = (*results)[index];
        const auto period = planetTickPeriodNanoseconds(session.timeline.confirmedClock);
        // Landing may have happened since the first reservation.
        session.playerTickPending = session.hasLanded;
        if (!engine::acceptSimulationTick(session.timeline, step.target) || !publishPlanetTick(session, step)) {
            rejectPlanetTick(session);
            return;
        }
        session.liveOriginNanoseconds += period;
    }
    finishRequest(session);
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick preparation failed: %s\n", failure.what());
    rejectPlanetTick(session);
}

} // namespace derivean::application
