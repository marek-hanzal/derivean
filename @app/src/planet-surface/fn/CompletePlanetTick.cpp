#include "planet-surface/fn/CompletePlanetTick.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <numbers>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

namespace {
using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;

SimulationProgress advancePlayerCandidate(PlanetSurfaceSessionState& session) {
    if (!session.hasLanded) {
        session.pendingMotion->timeline.confirmed = session.timeline.targetClock;
        return SimulationProgress::CaughtUp;
    }
    constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
    constexpr double horizonMeters =
        outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters = std::hypot(radiusMeters, horizonMeters) - radiusMeters - eyeHeightMeters;
    // Bound a manual warp even if contact never settles. Reserve a second
    // 16 seconds of collision intervals for passive motion after key release.
    // Pending consumes the whole allowance, irrespective of how often we poll.
    constexpr std::size_t maximumIntervalsPerTick = 4096;
    constexpr std::size_t movementStepsPerWake = 16;
    auto& draft = *session.pendingMotion;
    const auto allowance = std::min(maximumIntervalsPerTick - draft.completedIntervals, movementStepsPerWake);
    const auto progress = wakeSurfaceMotion(draft.timeline, session.pendingExplorer, *session.collision,
                                            {session.timeline.targetClock, allowance}, radiusMeters,
                                            simulation::gravity::standardGravityMetersPerSecondSquared,
                                            maximumAltitudeMeters, &session.terrain, MotionBoundary::TickEndpoint);
    if (progress == SimulationProgress::Pending) {
        draft.completedIntervals += allowance;
        if (draft.completedIntervals == maximumIntervalsPerTick) {
            std::fprintf(stderr, "[surface] Movement did not settle within the tick work limit.\n");
            return SimulationProgress::Rejected;
        }
    }
    return progress;
}

void discardCandidate(PlanetSurfaceSessionState& session) {
    session.pendingPublication.reset();
    session.pendingMotion.reset();
    session.pendingExplorer = {};
    session.activeGenerationStepStart.reset();
    session.computing = session.advancing = false;
}

} // namespace

void rejectPlanetTick(PlanetSurfaceSessionState& session) {
    std::fprintf(stderr, "[surface] Rejected tick at %.17g + %.17g s.\n", session.timeline.targetClock.epochSeconds,
                 session.timeline.targetClock.localSeconds);
    engine::rejectSimulationTick(session.timeline);
    session.planetWorker->discardPending();
    session.collision->invalidateTerrain();
    discardCandidate(session);
    session.failed = true;
    session.runningClock = false;
}

void completePlanetTick(PlanetSurfaceSessionState& session) try {
    const auto& timeline = session.timeline;
    const auto target = timeline.targetClock;
    if (!engine::hasUnfinishedTick(timeline) || !session.pendingMotion ||
        !areSimulationClocksEqual(session.planetState.clock, timeline.confirmedClock)) {
        rejectPlanetTick(session);
        return;
    }
    // Motion and planetary evolution consume the same committed interval independently.
    // Neither candidate is published until both finish and agree on the endpoint.
    if (!session.pendingPublication) {
        session.pendingPublication = session.planetWorker->takeReady();
    }
    auto& motion = session.pendingMotion->timeline;
    // Reaching the endpoint can still leave an input at that instant to consume.
    const auto progress = advancePlayerCandidate(session);
    if (progress == SimulationProgress::Rejected ||
        (session.pendingPublication && !session.pendingPublication->candidate)) {
        rejectPlanetTick(session);
        return;
    }
    if (progress == SimulationProgress::Pending || !session.pendingPublication) {
        return;
    }
    auto& next = *session.pendingPublication->candidate;
    if (!areSimulationClocksEqual(next.clock, target) || !areSimulationClocksEqual(motion.confirmed, target) ||
        next.grid != session.planetState.grid || next.configuration.seed != session.planetState.configuration.seed) {
        rejectPlanetTick(session);
        return;
    }
    auto navigation = session.navigation;
    if (navigation.opened) {
        if (!navigation.camera.orbitalFlatMapEnabled) {
            navigation.camera.orbitalAzimuthRadians =
                std::remainder(navigation.camera.orbitalAzimuthRadians + next.astronomy.planet.wrappedSpinPhaseRadians -
                                   session.planetState.astronomy.planet.wrappedSpinPhaseRadians,
                               2.0 * std::numbers::pi);
        }
        keepGlobeCameraOutsideMoon(navigation.camera, next.astronomy.moon,
                                   simulation::planet::planetReferenceRadiusMeters);
    }
    const bool generating = !isPlanetGenerationComplete(timeline.confirmedClock);
    const bool enteringLivePlay = generating && isPlanetGenerationComplete(target);
    // Allocate before the no-throw publication. A failed layer must leave both snapshots intact.
    auto solarLayer = render::world::buildSolarIrradianceLayer(next.incidentSolarIrradianceWattsPerSquareMeter);
    const bool committed = engine::commitSimulationTick(session.timeline, target, [&]() noexcept {
        session.explorer = session.pendingExplorer;
        commitSurfaceMotion(session.motion, *session.pendingMotion);
        session.navigation = navigation;
        session.planetState = std::move(next);
        session.surfaceMap.solarIrradiance = std::move(solarLayer);
        if (navigation.mapMode == engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance) {
            session.surfaceMap.visualRevision = session.nextSurfaceMapRevision++;
        }
        session.surfaceMap.snapshotRevision = ++session.snapshotRevision;
        session.benchmark.lastStepWallMilliseconds = session.pendingPublication->computeWallMilliseconds;
        if (generating) {
            session.benchmark.cumulativeGenerationWallMilliseconds += session.benchmark.lastStepWallMilliseconds;
        }
    });
    if (!committed) {
        rejectPlanetTick(session);
        return;
    }
    ++session.benchmark.completedStepCount;
    if (enteringLivePlay) {
        session.runningClock = false;
    }
    discardCandidate(session);
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick preparation failed: %s\n", failure.what());
    rejectPlanetTick(session);
}

} // namespace derivean::application
