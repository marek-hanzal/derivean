#include "planet-surface/fn/CompletePlanetTick.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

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
    constexpr double radiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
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
    session.progressClock = session.timeline.confirmedClock;
}

} // namespace

void rejectPlanetTick(PlanetSurfaceSessionState& session) {
    std::fprintf(stderr, "[surface] Rejected tick at %.17g + %.17g s.\n", session.timeline.targetClock.epochSeconds,
                 session.timeline.targetClock.localSeconds);
    engine::rejectSimulationTick(session.timeline);
    // The worker cache may already include private intermediate ages.
    session.coolingWorker->discardPending();
    session.collision->invalidateTerrain();
    discardCandidate(session);
    session.failed = true;
    session.runningClock = false;
}

void completePlanetTick(PlanetSurfaceSessionState& session) try {
    const auto& timeline = session.timeline;
    const auto target = timeline.targetClock;
    const bool newThermalSample = session.pendingPublication.has_value();
    if (!engine::hasUnfinishedTick(timeline) || !session.pendingMotion ||
        (newThermalSample &&
         (!session.pendingPublication->secularThermal ||
          session.pendingPublication->worldRunIdentifier != session.worldRunIdentifier ||
          !session.pendingPublication->secularThermal->lastAdvanceSucceeded ||
          session.pendingPublication->secularThermal->elapsedSeconds != toApproximateTotalSeconds(target) ||
          !areSimulationClocksEqual(session.pendingPublication->clock, target))) ||
        (!newThermalSample && toApproximateTotalSeconds(target) != session.secularThermalState.elapsedSeconds)) {
        rejectPlanetTick(session);
        return;
    }
    const auto progress = advancePlayerCandidate(session);
    if (progress == SimulationProgress::Pending) {
        session.computing = true;
        return;
    }
    if (progress != SimulationProgress::CaughtUp) {
        rejectPlanetTick(session);
        return;
    }

    // Build everything that can fail off the published state. This session
    // has no UI or collision handles and cannot notify observers.
    PlanetSurfaceSessionState candidate{};
    candidate.timeline.confirmedClock = target;
    candidate.explorer = session.pendingExplorer;
    candidate.navigation = session.navigation;
    candidate.astronomy = session.astronomy;
    candidate.astronomyClock = session.astronomyClock;
    candidate.orbitConfiguration = session.orbitConfiguration;
    synchronizePlanetAstronomy(candidate);
    if (newThermalSample) {
        candidate.terrain = session.terrain;
        candidate.worldRunIdentifier = session.worldRunIdentifier;
        candidate.snapshotRevision = session.snapshotRevision + 1U;
        candidate.nextSurfaceMapRevision = session.nextSurfaceMapRevision;
        preparePlanetCoolingSnapshot(candidate, std::move(*session.pendingPublication->secularThermal), true);
    }
    const bool enteringLivePlay =
        !isPlanetGenerationComplete(timeline.confirmedClock) && isPlanetGenerationComplete(target);
    const bool reliefChanged = newThermalSample && candidate.terrain.revision != session.terrain.revision;
    const bool committed = engine::commitSimulationTick(session.timeline, target, [&]() noexcept {
        session.explorer = candidate.explorer;
        commitSurfaceMotion(session.motion, *session.pendingMotion);
        session.navigation = candidate.navigation;
        session.astronomy = candidate.astronomy;
        session.astronomyClock = candidate.astronomyClock;
        ++session.snapshotRevision;
        if (newThermalSample) {
            session.coolingWorker->confirmPending();
            session.secularThermalState = std::move(candidate.secularThermalState);
            session.terrain = std::move(candidate.terrain);
            session.planetEvents = std::move(candidate.planetEvents);
            session.surfaceMap = std::move(candidate.surfaceMap);
            session.nextSurfaceMapRevision = candidate.nextSurfaceMapRevision;
        }
        session.surfaceMap.snapshotRevision = session.snapshotRevision;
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
    if (reliefChanged) {
        session.collision->invalidateTerrain();
        session.teleport->cancel();
    }
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick preparation failed: %s\n", failure.what());
    rejectPlanetTick(session);
}

} // namespace derivean::application
