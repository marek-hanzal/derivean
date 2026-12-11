#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <optional>

namespace derivean::simulation::chronology {

[[nodiscard]] inline bool isPlanetGenerationComplete(const time::SimulationClock& confirmed) noexcept {
    return time::isFiniteSimulationClock(confirmed) &&
           time::compareSimulationClocks(confirmed, planetGenerationEnd) >= 0;
}

[[nodiscard]] inline std::optional<time::SimulationClock> planPlanetAdvance(const time::SimulationClock& confirmed,
                                                                            double seconds) noexcept {
    if (!time::isFiniteSimulationClock(confirmed) || !std::isfinite(seconds) || seconds <= 0.0) {
        return std::nullopt;
    }
    const bool livePlay = isPlanetGenerationComplete(confirmed);
    if (livePlay && seconds > maximumLiveAdvanceSeconds) {
        return std::nullopt;
    }
    // Saturate before adding an arbitrarily large generation request to the clock.
    if (!livePlay && seconds >= planetGenerationEnd.epochSeconds) {
        return planetGenerationEnd;
    }
    const auto target = time::advanceSimulationClock(confirmed, seconds);
    if (!time::isFiniteSimulationClock(target)) {
        return std::nullopt;
    }
    if (!livePlay && time::compareSimulationClocks(target, planetGenerationEnd) >= 0) {
        return planetGenerationEnd;
    }
    return time::compareSimulationClocks(target, confirmed) > 0 ? std::optional{target} : std::nullopt;
}

} // namespace derivean::simulation::chronology
