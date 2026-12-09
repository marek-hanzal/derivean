#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <optional>

namespace derivean::simulation::chronology {

[[nodiscard]] inline bool isPlanetGenerationComplete(const time::SimulationClock& confirmed) noexcept {
    return time::compareSimulationClocks(confirmed, planetGenerationEnd) >= 0;
}

[[nodiscard]] inline std::optional<time::SimulationClock> planPlanetAdvance(
    const time::SimulationClock& confirmed, double seconds) noexcept {
    if (!std::isfinite(seconds) || seconds <= 0.0) return std::nullopt;
    const bool livePlay = isPlanetGenerationComplete(confirmed);
    if (livePlay && seconds > maximumLiveAdvanceSeconds) return std::nullopt;
    // Saturate before adding an arbitrarily large generation request to the clock.
    if (!livePlay && seconds >= planetGenerationEnd.epochSeconds) return planetGenerationEnd;
    const auto target = time::advanceSimulationClock(confirmed, seconds);
    if (!livePlay && time::compareSimulationClocks(target, planetGenerationEnd) >= 0) return planetGenerationEnd;
    return time::compareSimulationClocks(target, confirmed) > 0 ? std::optional{target} : std::nullopt;
}

// Requested publication endpoints for an in-progress advance. The solver owns its physical step size.
[[nodiscard]] inline time::SimulationClock nextPlanetAdvancePublication(
    const time::SimulationClock& confirmed, const time::SimulationClock& target) noexcept {
    constexpr double livePublicationSeconds = 60.0;
    constexpr double firstGenerationPublicationSeconds = 1'000'000.0 * secondsPerJulianYear;
    const double interval = isPlanetGenerationComplete(confirmed) ? livePublicationSeconds :
        std::max(firstGenerationPublicationSeconds, time::toTotalSeconds(confirmed));
    const auto sample = time::advanceSimulationClock(confirmed, interval);
    return time::compareSimulationClocks(sample, target) < 0 ? sample : target;
}

} // namespace derivean::simulation::chronology
