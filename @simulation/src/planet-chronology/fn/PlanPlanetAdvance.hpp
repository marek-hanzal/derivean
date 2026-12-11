#pragma once

#include "planet-chronology/constant/GeologicalEonBoundaries.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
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

inline constexpr double minimumLiveTimelapsePublicationSeconds = 60.0;
inline constexpr int maximumLiveTimelapsePublicationFrames = 180;

// Steady-rate timelapse cadence for live-play fast-forward jumps: keeps 60 s steps for short jumps (<= 3 h)
// and scales smoothly to at most 180 uniform frames (~3 s at 60 FPS) for multi-day through +1 yr jumps.
[[nodiscard]] inline double computeLiveTimelapsePublicationStepSeconds(double requestedAdvanceSeconds) noexcept {
    if (!std::isfinite(requestedAdvanceSeconds) || requestedAdvanceSeconds <= 0.0) {
        return minimumLiveTimelapsePublicationSeconds;
    }
    const double scaledStepSeconds =
        requestedAdvanceSeconds / static_cast<double>(maximumLiveTimelapsePublicationFrames);
    return std::max(minimumLiveTimelapsePublicationSeconds, scaledStepSeconds);
}

// Requested publication endpoints for an in-progress advance. The solver owns its physical step size.
// During 0 -> 4.568 Gyr generation, publish progressive early-Hadean cooling frames and geological eon
// milestones so the globe and progress bar visibly evolve rather than blocking on a single 1 Myr jump.
[[nodiscard]] inline time::SimulationClock nextPlanetAdvancePublication(
    const time::SimulationClock& confirmed, const time::SimulationClock& target,
    double livePublicationStepSeconds = minimumLiveTimelapsePublicationSeconds) noexcept {
    if (isPlanetGenerationComplete(confirmed)) {
        const double publicationStepSeconds = (std::isfinite(livePublicationStepSeconds) &&
                                               livePublicationStepSeconds > minimumLiveTimelapsePublicationSeconds)
                                                  ? livePublicationStepSeconds
                                                  : minimumLiveTimelapsePublicationSeconds;
        const auto sample = time::advanceSimulationClock(confirmed, publicationStepSeconds);
        if (time::compareSimulationClocks(sample, target) >= 0) {
            return target;
        }
        const double remainingSeconds = time::computeSimulationClockDifferenceSeconds(target, sample);
        return remainingSeconds <= 1.0e-6 * publicationStepSeconds ? target : sample;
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
