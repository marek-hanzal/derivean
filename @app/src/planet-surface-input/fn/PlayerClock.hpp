#pragma once

#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::application {

// Admission fixes the endpoint for input ordering. Only publication makes it
// available to motion, including a final partial pulse at the generation boundary.
[[nodiscard]] inline simulation::time::SimulationClock reservedPlayerClock(
    const PlanetSurfaceSessionState& session) noexcept {
    using namespace simulation::time;
    if (!session.playerTickPending) {
        return session.playerTargetClock;
    }
    const double interval =
        computeSimulationClockDifferenceSeconds(session.timeline.targetClock, session.timeline.confirmedClock);
    return advanceSimulationClock(session.playerTargetClock, interval);
}

[[nodiscard]] inline bool hasDuePlayerInput(const engine::surfaceExplorer::SurfaceMotionTimeline& motion,
                                            simulation::time::SimulationClock through) noexcept {
    return !motion.inputs.empty() &&
           simulation::time::compareSimulationClocks(motion.inputs.front().clock, through) <= 0;
}

[[nodiscard]] inline bool playerStopped(const PlanetSurfaceSessionState& session) noexcept {
    if ((session.hasLanded && session.runningClock) || session.playerTickPending) {
        return false;
    }
    return session.playerMotionFailed ||
           (session.playerTerrainHistory.empty() && session.motion.inputs.empty() &&
            simulation::time::areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock));
}

void placePlayerAtCurrentTime(PlanetSurfaceSessionState& session);
void pollPlayerMotion(PlanetSurfaceSessionState& session);
void resetPlayerClock(PlanetSurfaceSessionState& session);
void discardUnissuedPlayerTime(PlanetSurfaceSessionState& session) noexcept;
void pausePlayerClock(PlanetSurfaceSessionState& session) noexcept;
[[nodiscard]] PlayerMotionStep preparePlayerMotionStep(const PlanetSurfaceSessionState& session);
void advancePlayerClock(PlanetSurfaceSessionState& session);

} // namespace derivean::application
