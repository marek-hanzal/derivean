#include "planet-surface-input/fn/PlayerClock.hpp"

#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

#include <cstdio>
#include <limits>

namespace derivean::application {

void resetPlayerClock(PlanetSurfaceSessionState& session) {
    session.motion = {};
    session.playerStartNanoseconds.reset();
    session.elapsedBeforePlayerRun = {};
}

void startPlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    if (!session.hasLanded || session.playerStartNanoseconds) {
        return;
    }
    session.playerStartNanoseconds = nowNanoseconds;
    // Reconcile keys released during pause at the frozen player time.
    queuePlanetSurfaceMotion(session, nowNanoseconds, requestedSurfacePose(session));
}

void pausePlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) noexcept {
    if (session.playerStartNanoseconds) {
        session.elapsedBeforePlayerRun = playerTimeAt(session, nowNanoseconds);
        session.playerStartNanoseconds.reset();
        session.controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
    }
}

void placePlayerAtCurrentTime(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    using namespace simulation::time;
    // The destination supersedes all travel through the placement event,
    // even if the new position happens to equal the old one.
    ++session.playerPlacementRevision;
    auto& motion = session.motion;
    const auto placement = playerTimeAt(session, nowNanoseconds);
    if (compareSimulationClocks(placement, motion.confirmed) > 0) {
        motion.confirmed = placement;
    }
    motion.inputs.clear();
    session.controls.jump = false;
    motion.held = readPlanetSurfaceMotion(session.controls);
}

void pollPlayerMotion(PlanetSurfaceSessionState& session) {
    auto result = session.playerWorker->takeReady();
    // A replacement world, landing or teleport supersedes the old pose.
    if (!result || result->terrain != session.terrain || result->placementRevision != session.playerPlacementRevision) {
        return;
    }
    if (result->progress == simulation::time::SimulationProgress::Rejected) {
        std::fprintf(stderr, "[surface] Rejected movement. Pausing at the last confirmed player pose.\n");
        session.elapsedBeforePlayerRun = session.motion.confirmed;
        session.playerStartNanoseconds.reset();
        session.motion.inputs.clear();
        session.motion.held = {};
        applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Pause});
        return;
    }
    commitSurfaceMotion(session.motion, result->motion);
    session.explorer = result->explorer;
}

void advancePlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    using namespace engine::surfaceExplorer;
    if (!session.hasLanded && session.launchMode == PlanetLaunchMode::GenerationInspector &&
        !session.navigation.opened && session.window) {
        // Tab and MCP can enter the inspector's surface at the existing spawn.
        session.hasLanded = true;
    }
    if (!session.hasLanded) {
        return;
    }
    if (session.runningClock && !session.playerStartNanoseconds) {
        startPlayerClock(session, nowNanoseconds);
    }
    if (session.playerWorker->pending() || playerStopped(session)) {
        return;
    }
    // SDL can timestamp a placement after the frame started. Wait for the
    // next observation instead of submitting a backwards interval.
    const auto target = playerTimeAt(session, nowNanoseconds);
    if (simulation::time::compareSimulationClocks(target, session.motion.confirmed) < 0) {
        return;
    }
    // A render observation never truncates a collision step. Pause seals the
    // last fractional interval and lets any backlog drain to that exact time.
    const auto boundary = session.playerStartNanoseconds ? MotionBoundary::Observation : MotionBoundary::TickEndpoint;
    session.playerWorker->request({session.terrain, session.planetState.grid->planetRadiusMeters,
                                   session.playerPlacementRevision, session.explorer,
                                   beginSurfaceMotion(session.motion), target, boundary});
}

} // namespace derivean::application
