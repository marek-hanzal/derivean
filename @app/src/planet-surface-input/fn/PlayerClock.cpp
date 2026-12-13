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
    session.playerTerrainHistory.clear();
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
    session.playerTerrainHistory.clear();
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
    if (!result || result->placementRevision != session.playerPlacementRevision) {
        return;
    }
    // Only publication appends to this history while a step is in flight.
    // A replacement outside that chain still invalidates the result.
    auto& history = session.playerTerrainHistory;
    const auto dispatched = result->terrainHistory.size();
    if (dispatched > history.size() ||
        result->terrain != (dispatched == history.size() ? session.terrain : history[dispatched].terrain)) {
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
    auto completed = result->completedIntervals;
    // A successor published during the solve may start exactly at its
    // endpoint. Retire that transition only after the last input there.
    const bool settled = result->progress == simulation::time::SimulationProgress::CaughtUp &&
                         !hasDuePlayerInput(session.motion, session.motion.confirmed);
    for (std::size_t index = completed; index < history.size(); ++index) {
        if (index == completed) {
            session.playerBeforeTerrainChanges = session.explorer;
        }
        const auto& next = index + 1 == history.size() ? session.terrain : history[index + 1].terrain;
        engine::surfaceExplorer::reconcileSurfaceSupport(session.explorer, session.planetState.grid->planetRadiusMeters,
                                                         *history[index].terrain, *next);
        if (settled && simulation::time::areSimulationClocksEqual(history[index].end, session.motion.confirmed)) {
            ++completed;
        }
    }
    history.erase(history.begin(), history.begin() + completed);
    if (session.steppingPlayer && playerStopped(session)) {
        session.steppingPlayer = false;
    }
}

PlayerMotionStep preparePlayerMotionStep(const PlanetSurfaceSessionState& session) {
    using namespace engine::surfaceExplorer;
    const auto& history = session.playerTerrainHistory;
    return {session.terrain,
            session.planetState.grid->planetRadiusMeters,
            session.playerPlacementRevision,
            history.empty() ? session.explorer : session.playerBeforeTerrainChanges,
            beginSurfaceMotion(session.motion),
            session.playerTargetClock,
            MotionBoundary::TickEndpoint,
            history};
}

void advancePlayerClock(PlanetSurfaceSessionState& session) {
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
    if (session.playerTerrainHistory.empty() && areSimulationClocksEqual(target, session.motion.confirmed) &&
        !hasDuePlayerInput(session.motion, target)) {
        return;
    }
    session.playerWorker->request(preparePlayerMotionStep(session));
}

} // namespace derivean::application
