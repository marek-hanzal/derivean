#pragma once

#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::time {

inline constexpr double kMacroEpochAdvanceThresholdSeconds = 86400.0; // Exact 1 day
inline constexpr double kLocalClockRolloverThresholdSeconds =
    86400.0; // Exact 1 day (5.184e6 ticks @ 60 Hz; exact multiple of 128 s, ulp <= 1.46e-11 s)

// Exact error-free sum (Knuth 1997, TAOCP Vol. 2, §4.2.2, Theorem B: TwoSum) returning a
// non-overlapping pair (epochSeconds, localSeconds) where epochSeconds + localSeconds equals
// firstValue + secondValue exactly in real arithmetic.
inline SimulationClock computeErrorFreeSum(double firstValue, double secondValue) noexcept {
    const double roundedSum = firstValue + secondValue;
    const double virtualSecondValue = roundedSum - firstValue;
    const double roundingResidual =
        (firstValue - (roundedSum - virtualSecondValue)) + (secondValue - virtualSecondValue);
    return SimulationClock{roundedSum, roundingResidual};
}

inline bool isFiniteSimulationClock(const SimulationClock& clock) noexcept {
    if (!std::isfinite(clock.epochSeconds) || !std::isfinite(clock.localSeconds)) {
        return false;
    }
    const SimulationClock normalized = computeErrorFreeSum(clock.epochSeconds, clock.localSeconds);
    return std::isfinite(normalized.epochSeconds) && std::isfinite(normalized.localSeconds);
}

inline SimulationClock makeSimulationClock(double epochSeconds, double localSeconds = 0.0) noexcept {
    const SimulationClock clock{epochSeconds, localSeconds};
    if (!isFiniteSimulationClock(clock)) {
        return SimulationClock{};
    }
    return clock;
}

// Converts any (epochSeconds, localSeconds) split into its unique canonical non-overlapping
// double-double normal form via Knuth TwoSum without changing the represented physical instant.
inline SimulationClock normalizeSimulationClock(const SimulationClock& clock) noexcept {
    if (!isFiniteSimulationClock(clock)) {
        return SimulationClock{};
    }
    return computeErrorFreeSum(clock.epochSeconds, clock.localSeconds);
}

// Lossy binary64 scalar projection of SimulationClock (~32 s ULP at 4.568 Gyr).
// SimulationClock is the sole authoritative time representation. Use this projection ONLY at
// explicit coarse-timescale boundaries: deep-time geological/secular thermal solvers, coarse UI
// age formatting (years/Gyr/progress), and legacy scalar telemetry mirrors paired with split clocks.
// NEVER use this for equality, ordering, backward-seek detection, cache invalidation, astronomy,
// or live gameplay physics — use compareSimulationClocks, areSimulationClocksEqual, and
// computeSimulationClockDifferenceSeconds instead.
inline double toApproximateTotalSeconds(const SimulationClock& clock) noexcept {
    return clock.epochSeconds + clock.localSeconds;
}

// Advances a SimulationClock by deltaSeconds while keeping |localSeconds| < 86,400 s (local ULP <= 1.46e-11 s,
// ~106-bit combined span across geological warps; increments below the local ULP round inside localSeconds).
inline SimulationClock advanceSimulationClock(const SimulationClock& clock, double deltaSeconds) noexcept {
    if (!isFiniteSimulationClock(clock) || !std::isfinite(deltaSeconds) || deltaSeconds == 0.0) {
        return clock;
    }
    SimulationClock updatedClock = clock;
    if (std::abs(deltaSeconds) >= kMacroEpochAdvanceThresholdSeconds) {
        const SimulationClock foldedEpoch = computeErrorFreeSum(updatedClock.epochSeconds, deltaSeconds);
        if (std::isfinite(foldedEpoch.epochSeconds) && std::isfinite(foldedEpoch.localSeconds)) {
            updatedClock.epochSeconds = foldedEpoch.epochSeconds;
            updatedClock.localSeconds += foldedEpoch.localSeconds;
        } else {
            // If epochSeconds + deltaSeconds would overflow before opposite-sign localSeconds cancels it,
            // fold through localSeconds first so representable sums like {DBL_MAX, -2^971} + 2^971 stay finite.
            updatedClock.localSeconds += deltaSeconds;
        }
    } else {
        if (std::abs(updatedClock.localSeconds) >= kLocalClockRolloverThresholdSeconds) {
            updatedClock = computeErrorFreeSum(updatedClock.epochSeconds, updatedClock.localSeconds);
        }
        updatedClock.localSeconds += deltaSeconds;
    }
    if (std::abs(updatedClock.localSeconds) >= kLocalClockRolloverThresholdSeconds) {
        const SimulationClock rolledClock = computeErrorFreeSum(updatedClock.epochSeconds, updatedClock.localSeconds);
        updatedClock.epochSeconds = rolledClock.epochSeconds;
        updatedClock.localSeconds = rolledClock.localSeconds;
    }
    return updatedClock;
}

// Returns the signed elapsed duration (endClock - startClock) [s] with full local precision even
// at 4.568 Gyr epochs and across differing (epochSeconds, localSeconds) splits.
inline double computeSimulationClockDifferenceSeconds(const SimulationClock& endClock,
                                                      const SimulationClock& startClock) noexcept {
    if (!isFiniteSimulationClock(endClock) || !isFiniteSimulationClock(startClock)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (endClock.epochSeconds == startClock.epochSeconds) {
        return endClock.localSeconds - startClock.localSeconds;
    }
    const SimulationClock normalizedEnd = normalizeSimulationClock(endClock);
    const SimulationClock normalizedStart = normalizeSimulationClock(startClock);
    const SimulationClock epochDifference =
        computeErrorFreeSum(normalizedEnd.epochSeconds, -normalizedStart.epochSeconds);
    if (!std::isfinite(epochDifference.epochSeconds) || !std::isfinite(epochDifference.localSeconds)) {
        return normalizedEnd.epochSeconds - normalizedStart.epochSeconds;
    }
    const SimulationClock localDifference =
        computeErrorFreeSum(normalizedEnd.localSeconds, -normalizedStart.localSeconds);
    const SimulationClock combinedMajor =
        computeErrorFreeSum(epochDifference.epochSeconds, localDifference.epochSeconds);
    return combinedMajor.epochSeconds +
           (combinedMajor.localSeconds + (epochDifference.localSeconds + localDifference.localSeconds));
}

// Exact total ordering on finite represented physical instants (-1 if left < right, 0 if equal, +1 if left > right).
// Callers must guard non-finite inputs with isFiniteSimulationClock before ordering.
inline int compareSimulationClocks(const SimulationClock& leftClock, const SimulationClock& rightClock) noexcept {
    const bool bothFinite = isFiniteSimulationClock(leftClock) && isFiniteSimulationClock(rightClock);
    if (bothFinite && leftClock.epochSeconds == rightClock.epochSeconds) {
        if (leftClock.localSeconds < rightClock.localSeconds) {
            return -1;
        }
        if (leftClock.localSeconds > rightClock.localSeconds) {
            return 1;
        }
        return 0;
    }
    const SimulationClock normalizedLeft = normalizeSimulationClock(leftClock);
    const SimulationClock normalizedRight = normalizeSimulationClock(rightClock);
    if (normalizedLeft.epochSeconds < normalizedRight.epochSeconds) {
        return -1;
    }
    if (normalizedLeft.epochSeconds > normalizedRight.epochSeconds) {
        return 1;
    }
    if (normalizedLeft.localSeconds < normalizedRight.localSeconds) {
        return -1;
    }
    if (normalizedLeft.localSeconds > normalizedRight.localSeconds) {
        return 1;
    }
    return 0;
}

inline bool areSimulationClocksEqual(const SimulationClock& leftClock, const SimulationClock& rightClock) noexcept {
    return isFiniteSimulationClock(leftClock) && isFiniteSimulationClock(rightClock) &&
           compareSimulationClocks(leftClock, rightClock) == 0;
}

inline SimulationClock clampNonNegativeSimulationClock(const SimulationClock& clock) noexcept {
    if (!isFiniteSimulationClock(clock)) {
        return SimulationClock{};
    }
    if (compareSimulationClocks(clock, SimulationClock{}) <= 0) {
        return SimulationClock{};
    }
    return clock;
}

// Effective rounding resolution [s] of a SimulationClock value: covers both the 106-bit double-double
// residual precision around epochSeconds and the 53-bit FP64 ULP of localSeconds.
inline double computeSimulationClockResolutionSeconds(const SimulationClock& clock) noexcept {
    constexpr double kDoubleEpsilon = std::numeric_limits<double>::epsilon();
    const double epochResidualResolutionSeconds = std::abs(clock.epochSeconds) * (kDoubleEpsilon * kDoubleEpsilon);
    const double localResolutionSeconds = std::abs(clock.localSeconds) * kDoubleEpsilon;
    return std::max({
        epochResidualResolutionSeconds,
        localResolutionSeconds,
        std::numeric_limits<double>::min(),
    });
}

} // namespace derivean::simulation::time
