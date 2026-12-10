#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "time/type/SimulationClock.hpp"

#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::astronomy {

namespace {

constexpr double kQuarterDaySeconds = 21600.0;
constexpr double kFullDaySeconds = 86400.0;
constexpr double kCanonicalJulianMonthSeconds = 2629800.0; // Exact 1/12 of a 365.25-day Julian year (30.4375 d)
constexpr double kCanonicalJulianYearSeconds = 12.0 * kCanonicalJulianMonthSeconds; // Exact 365.25-day Julian year
constexpr double kCanonicalCenturySeconds = 100.0 * kCanonicalJulianYearSeconds;    // Exact 100-year geological quantum
constexpr double kCanonicalMillenniumSeconds =
    1000.0 * kCanonicalJulianYearSeconds; // Exact 1,000-year deep-time quantum
constexpr double kDeepGeologicalEpochStartSeconds =
    10000.0 * kCanonicalJulianYearSeconds;                     // Transition from 100 y -> 1 ky quantum
constexpr double kMinimumEpochTransitionGuardSeconds = 1.0e-9; // 1 ns << 1/60 s live micro-step
constexpr double kClockResolutionToleranceMultiplier = 1024.0;
constexpr double kStepAccumulationEpsilonMultiplier = 2048.0; // Bounded ~1024-frame FP64 accumulation (Higham 2002)

} // namespace

double computeEpochTransitionToleranceSeconds(const time::SimulationClock& elapsedSimulationClock,
                                              double epochBoundarySeconds) noexcept {
    constexpr double kDoubleEpsilon = std::numeric_limits<double>::epsilon();
    const double clockResolutionBoundSeconds =
        kClockResolutionToleranceMultiplier * time::computeSimulationClockResolutionSeconds(elapsedSimulationClock);
    const double boundaryResidualBoundSeconds =
        std::isfinite(epochBoundarySeconds)
            ? (kClockResolutionToleranceMultiplier * std::abs(epochBoundarySeconds) * (kDoubleEpsilon * kDoubleEpsilon))
            : 0.0;
    return std::max({
        clockResolutionBoundSeconds,
        boundaryResidualBoundSeconds,
        kMinimumEpochTransitionGuardSeconds,
    });
}

double computeStepAlignmentToleranceSeconds(const time::SimulationClock& elapsedSimulationClock,
                                            double referenceDurationSeconds) noexcept {
    constexpr double kDoubleEpsilon = std::numeric_limits<double>::epsilon();
    const double epochTransitionToleranceSeconds =
        computeEpochTransitionToleranceSeconds(elapsedSimulationClock, referenceDurationSeconds);
    const double durationAccumulationBoundSeconds =
        std::isfinite(referenceDurationSeconds)
            ? (kStepAccumulationEpsilonMultiplier * std::abs(referenceDurationSeconds) * kDoubleEpsilon)
            : 0.0;
    return std::max(epochTransitionToleranceSeconds, durationAccumulationBoundSeconds);
}

double computeCanonicalGeologicalEpochQuantumSeconds(const time::SimulationClock& elapsedSimulationClock) noexcept {
    const time::SimulationClock clampedElapsedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    const double centuryBoundaryToleranceSeconds =
        computeEpochTransitionToleranceSeconds(clampedElapsedClock, kCanonicalCenturySeconds);
    const double distanceToCenturyEpochSeconds = time::computeSimulationClockDifferenceSeconds(
        time::makeSimulationClock(kCanonicalCenturySeconds), clampedElapsedClock);
    if (distanceToCenturyEpochSeconds > centuryBoundaryToleranceSeconds) {
        return std::min(kCanonicalJulianMonthSeconds, distanceToCenturyEpochSeconds);
    }
    const double deepEpochBoundaryToleranceSeconds =
        computeEpochTransitionToleranceSeconds(clampedElapsedClock, kDeepGeologicalEpochStartSeconds);
    const double distanceToDeepEpochSeconds = time::computeSimulationClockDifferenceSeconds(
        time::makeSimulationClock(kDeepGeologicalEpochStartSeconds), clampedElapsedClock);
    if (distanceToDeepEpochSeconds > deepEpochBoundaryToleranceSeconds) {
        return std::min(kCanonicalCenturySeconds, distanceToDeepEpochSeconds);
    }
    return kCanonicalMillenniumSeconds;
}

double computeCanonicalGeologicalEpochQuantumSeconds(double elapsedSimulationSeconds) noexcept {
    return computeCanonicalGeologicalEpochQuantumSeconds(time::makeSimulationClock(elapsedSimulationSeconds));
}

double computeCanonicalMacroStepQuantumSeconds(const PlanetaryOrbitConfiguration& /*configuration*/,
                                               const time::SimulationClock& elapsedSimulationClock,
                                               double remainingSeconds) noexcept {
    if (!std::isfinite(remainingSeconds) || remainingSeconds <= 0.0) {
        return 0.0;
    }
    const double monthToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalJulianMonthSeconds);
    if (remainingSeconds < kCanonicalJulianMonthSeconds - monthToleranceSeconds) {
        const double fullDayToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kFullDaySeconds);
        if (remainingSeconds > kFullDaySeconds + fullDayToleranceSeconds) {
            return kFullDaySeconds;
        }
        const double quarterDayToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kQuarterDaySeconds);
        if (remainingSeconds > kQuarterDaySeconds + quarterDayToleranceSeconds) {
            return kQuarterDaySeconds;
        }
        return remainingSeconds;
    }

    const double geologicalEpochQuantumSeconds = computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock);
    const double geologicalQuantumToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, geologicalEpochQuantumSeconds);
    if (remainingSeconds >= geologicalEpochQuantumSeconds - geologicalQuantumToleranceSeconds) {
        return std::min(remainingSeconds, geologicalEpochQuantumSeconds);
    }
    const double centuryToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalCenturySeconds);
    if (remainingSeconds >= kCanonicalCenturySeconds - centuryToleranceSeconds) {
        return std::min(remainingSeconds, kCanonicalCenturySeconds);
    }
    return std::min(remainingSeconds, kCanonicalJulianMonthSeconds);
}

double computeCanonicalMacroStepQuantumSeconds(const PlanetaryOrbitConfiguration& configuration,
                                               double elapsedSimulationSeconds, double remainingSeconds) noexcept {
    return computeCanonicalMacroStepQuantumSeconds(configuration, time::makeSimulationClock(elapsedSimulationSeconds),
                                                   remainingSeconds);
}

} // namespace derivean::simulation::astronomy
