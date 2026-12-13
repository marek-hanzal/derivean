#include "planet-surface-input/fn/PlayerClock.hpp"

#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

#include <cstdio>
#include <limits>

namespace derivean::application {

void resetPlayerClock(PlanetSurfaceSessionState& session) {
    // A replacement world can reuse its predecessor's terrain when the voxel profile is identical.
    ++session.playerPlacementRevision;
    session.motion = {};
    session.playerTargetClock = {};
    session.playerTickPending = false;
    session.steppingPlayer = false;
    session.playerMotionFailed = false;
}

void discardUnissuedPlayerTime(PlanetSurfaceSessionState& session) noexcept {
    // When the pacer drops time, keep all transitions in SDL order at the
    // last reachable instant. A worker can only have read through the paid prefix.
    const auto limit = reservedPlayerClock(session);
    auto& inputs = session.motion.inputs;
    for (auto command = inputs.rbegin(); command != inputs.rend(); ++command) {
        if (simulation::time::compareSimulationClocks(command->clock, limit) <= 0) {
            break;
        }
        command->clock = limit;
    }
}

void pausePlayerClock(PlanetSurfaceSessionState& session) noexcept {
    discardUnissuedPlayerTime(session);
    session.controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
}

void placePlayerAtCurrentTime(PlanetSurfaceSessionState& session) {
    if (session.terrain && session.planetState.grid) {
        engine::surfaceExplorer::settleSurfaceLanding(session.explorer, session.planetState.grid->planetRadiusMeters,
                                                      *session.terrain);
    }
    // Placement retires already granted travel only. A pending planet can
    // still fail, so its reserved endpoint cannot become a confirmed pose.
    ++session.playerPlacementRevision;
    if (session.steppingPlayer) {
        session.playerTickPending = false;
        session.steppingPlayer = false;
    }
    session.playerMotionFailed = false;
    auto& motion = session.motion;
    motion.confirmed = session.playerTargetClock;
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
        // Keep the entire uncommitted command queue and its granted target.
        // Only an explicit resume, placement or reset may retry a failed solve.
        session.playerMotionFailed = true;
        session.steppingPlayer = false;
        applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Pause});
        return;
    }
    commitSurfaceMotion(session.motion, result->motion);
    session.explorer = result->explorer;
    if (session.steppingPlayer && playerStopped(session)) {
        session.steppingPlayer = false;
    }
}

void advancePlayerClock(PlanetSurfaceSessionState& session) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    if (!session.hasLanded && session.launchMode == PlanetLaunchMode::GenerationInspector &&
        !session.navigation.opened && session.window) {
        // Tab and MCP can enter the inspector's surface at the existing spawn.
        session.hasLanded = true;
        queuePlanetSurfaceMotion(session, session.liveOriginNanoseconds, requestedSurfacePose(session));
    }
    // A transition at the current instant must not reach the worker before its planetary tick commits.
    if ((session.steppingPlayer && session.playerTickPending) || !session.hasLanded || session.playerMotionFailed ||
        session.playerWorker->pending()) {
        return;
    }
    const auto target = session.playerTargetClock;
    const auto& inputs = session.motion.inputs;
    if (areSimulationClocksEqual(target, session.motion.confirmed) &&
        (inputs.empty() || compareSimulationClocks(inputs.front().clock, target) > 0)) {
        return;
    }
    session.playerWorker->request({session.terrain, session.planetState.grid->planetRadiusMeters,
                                   session.playerPlacementRevision, session.explorer,
                                   beginSurfaceMotion(session.motion), target, MotionBoundary::TickEndpoint});
}

} // namespace derivean::application
