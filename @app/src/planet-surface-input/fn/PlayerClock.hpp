#pragma once

#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::application {

// The player consumes elapsed play time. The planet's age, queue, and tick
// duration never enter a control timestamp.
[[nodiscard]] inline simulation::time::SimulationClock playerTimeAt(const PlanetSurfaceSessionState& session,
                                                                    std::uint64_t nowNanoseconds) noexcept {
    const auto start = session.playerStartNanoseconds;
    if (!start || nowNanoseconds <= *start) {
        return session.elapsedBeforePlayerRun;
    }
    const double seconds = static_cast<double>(nowNanoseconds - *start) / static_cast<double>(SDL_NS_PER_SECOND);
    return simulation::time::advanceSimulationClock(session.elapsedBeforePlayerRun, seconds);
}

[[nodiscard]] inline bool playerStopped(const PlanetSurfaceSessionState& session) noexcept {
    return !session.playerStartNanoseconds && session.motion.inputs.empty() &&
           simulation::time::areSimulationClocksEqual(session.motion.confirmed, session.elapsedBeforePlayerRun);
}

void placePlayerAtCurrentTime(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);
void pollPlayerMotion(PlanetSurfaceSessionState& session);
void resetPlayerClock(PlanetSurfaceSessionState& session);
void startPlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);
void pausePlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) noexcept;
void advancePlayerClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);

} // namespace derivean::application
