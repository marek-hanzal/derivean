#pragma once

#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include <chrono>
#include <thread>

namespace derivean::application::test {

inline bool drainPlanet(PlanetSurfaceSessionState& session) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
    while (session.computing && std::chrono::steady_clock::now() < deadline) {
        pollPlanetStep(session);
        std::this_thread::yield();
    }
    return !session.computing && !session.failed;
}

inline bool collectPlayerStep(PlanetSurfaceSessionState& session) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
    while (session.playerWorker->pending() && std::chrono::steady_clock::now() < deadline) {
        pollPlayerMotion(session);
        std::this_thread::yield();
    }
    return !session.playerWorker->pending();
}

inline bool runPlayerStep(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    advancePlayerClock(session, nowNanoseconds);
    return collectPlayerStep(session);
}

} // namespace derivean::application::test
