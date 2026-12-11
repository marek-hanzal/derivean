#pragma once

#include "planet-chronology/constant/GeologicalEonBoundaries.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <array>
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

// Private generation progress only. The solver selects all physical steps.
// One accepted live advance always has a single observation at its endpoint.
[[nodiscard]] inline time::SimulationClock nextPlanetProgressTarget(const time::SimulationClock& confirmed,
                                                                    const time::SimulationClock& target) noexcept {
    if (isPlanetGenerationComplete(confirmed)) {
        return target;
    }
    constexpr std::array<double, 16> generationMilestoneYears{
        100.0,
        1'000.0,
        10'000.0,
        100'000.0,
        1'000'000.0,
        10'000'000.0,
        100'000'000.0,
        archeanStartYears,
        1'000'000'000.0,
        1'500'000'000.0,
        proterozoicStartYears,
        2'500'000'000.0,
        3'000'000'000.0,
        3'500'000'000.0,
        phanerozoicStartYears,
        4'300'000'000.0,
    };
    for (const double milestoneYears : generationMilestoneYears) {
        const auto milestoneClock = time::makeSimulationClock(milestoneYears * secondsPerJulianYear);
        if (time::compareSimulationClocks(milestoneClock, confirmed) > 0 &&
            time::compareSimulationClocks(milestoneClock, target) < 0) {
            return milestoneClock;
        }
    }
    return target;
}

} // namespace derivean::simulation::chronology
