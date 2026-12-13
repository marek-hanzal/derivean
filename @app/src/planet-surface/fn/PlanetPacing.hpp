#pragma once

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"

#include <SDL3/SDL_timer.h>
#include <algorithm>
#include <cstdint>

namespace derivean::application {

// Both periods are integral nanoseconds. Generation admits at most one slower pulse.
[[nodiscard]] inline std::uint64_t planetTickPeriodNanoseconds(simulation::time::SimulationClock clock) noexcept {
    return simulation::chronology::isPlanetGenerationComplete(clock) ? SDL_NS_PER_SECOND / 128 : SDL_NS_PER_SECOND / 4;
}

[[nodiscard]] inline std::uint64_t duePlanetTicks(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds,
                                                  std::uint64_t period) noexcept {
    constexpr std::uint64_t maximumLiveBacklogTicks = 16;
    // Each pending result owns a full inventory and map. Prepare at most 31.25 ms of live
    // time at once, leaving the remaining due pulses on the source clock for the next poll.
    constexpr std::uint64_t maximumPreparedTicks = 4;
    if (!session.runningClock || nowNanoseconds < session.liveOriginNanoseconds) {
        return 0;
    }
    const auto maximumTicks = simulation::chronology::isPlanetGenerationComplete(session.timeline.confirmedClock)
                                  ? maximumLiveBacklogTicks
                                  : 1U;
    auto tickCount = (nowNanoseconds - session.liveOriginNanoseconds) / period;
    if (tickCount == 0) {
        return 0;
    }
    if (engine::hasUnfinishedTick(session.timeline)) {
        if (tickCount > maximumTicks) {
            discardUnissuedPlayerTime(session);
        }
        return 0;
    }
    const double seconds = static_cast<double>(period) / static_cast<double>(SDL_NS_PER_SECOND);
    if (simulation::time::computeSimulationClockDifferenceSeconds(
            session.playerTargetClock, session.motion.confirmed) >= seconds * static_cast<double>(maximumTicks)) {
        // Movement has a full backlog. Keep serving input and frames while it drains.
        session.liveOriginNanoseconds = nowNanoseconds;
        discardUnissuedPlayerTime(session);
        return 0;
    }
    if (tickCount > maximumTicks) {
        // A stall cannot create a catch-up queue. Retain one pulse to restart.
        session.liveOriginNanoseconds = nowNanoseconds - period;
        discardUnissuedPlayerTime(session);
        tickCount = 1;
    }
    return std::min(tickCount, maximumPreparedTicks);
}

} // namespace derivean::application
