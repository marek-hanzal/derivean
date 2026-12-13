#include "planet-surface-input/fn/StepPlayer.hpp"

#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

namespace derivean::application {

const char* stepPlayer(PlanetSurfaceSessionState& session, const engine::surfaceExplorer::TimedSurfaceMotion& command,
                       double seconds) {
    using namespace engine::surfaceExplorer;
    if (!isPlanetTimelineIdle(session) || !session.hasLanded || !playerStopped(session) || session.playerMotionFailed ||
        session.playerWorker->pending() ||
        !simulation::time::areSimulationClocksEqual(command.clock, session.motion.confirmed)) {
        return "A player step requires a stopped player at the current confirmed time.";
    }
    // Build both transitions before admitting a tick. No allocation or input validation may fail after admission.
    SurfaceMotionTimeline staged{.confirmed = session.motion.confirmed};
    auto release = command;
    release.motion = {};
    if (!queueSurfaceMotion(staged, command) || !queueSurfaceMotion(staged, release)) {
        return "Invalid timed player input.";
    }
    if (const auto* error = requestPlanetAdvance(session, seconds)) {
        return error;
    }
    session.playerTickPending = true;
    session.steppingPlayer = true;
    // Use the actual split-clock interval reserved by the planet. Rounding the requested seconds separately
    // can put the release just beyond the last reachable instant at geological epochs.
    staged.inputs.back().clock = reservedPlayerClock(session);
    session.motion.inputs.swap(staged.inputs);
    return nullptr;
}

} // namespace derivean::application
