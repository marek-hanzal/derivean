#include "planet-surface/fn/CompletePlanetTick.hpp"

#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/PlanetPacing.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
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
        map.worldRunIdentifier != session.worldRunIdentifier || map.snapshotRevision != session.snapshotRevision) {
        return false;
    }
    auto& next = *result.candidate;
    // The reference geometry is fixed for this run. Keep the current slice, including any depth change
    // made while the worker was preparing the sunlight for this endpoint.
    if (!areSimulationClocksEqual(next.clock, target) || next.grid != confirmed.grid ||
        next.configuration.seed != confirmed.configuration.seed || next.materials != result.inputMaterials ||
        !matchesPlanetGeometry(next, map) || !matchesPlanetSunlight(next, result.solarIrradiance, result.solarEnergy) ||
        (next.incidentSolarEnergy &&
         result.solarEnergy.durationSeconds != computeSimulationClockDifferenceSeconds(target, result.inputClock))) {
        return false;
    }

    // Use the camera as it is now, including input received during the computation.
    auto navigation = session.navigation;
    if (navigation.opened) {
        if (!navigation.camera.orbitalFlatMapEnabled) {
            navigation.camera.orbitalAzimuthRadians =
                std::remainder(navigation.camera.orbitalAzimuthRadians + next.astronomy.planet.wrappedSpinPhaseRadians -
                                   session.planetState.astronomy.planet.wrappedSpinPhaseRadians,
                               2.0 * std::numbers::pi);
        }
        keepGlobeCameraOutsideMoon(navigation.camera, next.astronomy.moon, next.grid->planetRadiusMeters);
    }
    const bool generating = !isPlanetGenerationComplete(timeline.confirmedClock);
    const bool enteringLivePlay = generating && isPlanetGenerationComplete(target);
    const bool committed = engine::commitSimulationTick(session.timeline, target, [&]() noexcept {
        session.playerTargetClock = reservedPlayerClock(session);
        session.navigation = navigation;
        session.planetState = std::move(next);
        session.surfaceMap.solarIrradiance = std::move(result.solarIrradiance);
        session.surfaceMap.solarEnergy = std::move(result.solarEnergy);
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        if (navigation.mapMode == Mode::SolarIrradiance || navigation.mapMode == Mode::SolarEnergy) {
            session.surfaceMap.visualRevision = session.nextSurfaceMapRevision++;
        }
        session.surfaceMap.snapshotRevision = ++session.snapshotRevision;
        session.benchmark.lastStepWallMilliseconds = result.computeWallMilliseconds;
        if (generating) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result.computeWallMilliseconds;
        }
        ++session.benchmark.completedStepCount;
    });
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
