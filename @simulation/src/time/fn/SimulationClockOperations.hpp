#pragma once

#include "time/type/SimulationClock.hpp"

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

inline SimulationClock makeSimulationClock(double epochSeconds, double localSeconds = 0.0) noexcept {
    if (!std::isfinite(epochSeconds) || !std::isfinite(localSeconds)) {
        return SimulationClock{};
    }
    return SimulationClock{epochSeconds, localSeconds};
}

// Converts any (epochSeconds, localSeconds) split into its unique canonical non-overlapping
// double-double normal form via Knuth TwoSum without changing the represented physical instant.
inline SimulationClock normalizeSimulationClock(const SimulationClock& clock) noexcept {
    if (!std::isfinite(clock.epochSeconds) || !std::isfinite(clock.localSeconds)) {
        return SimulationClock{};
    }
    return computeErrorFreeSum(clock.epochSeconds, clock.localSeconds);
}

inline double toTotalSeconds(const SimulationClock& clock) noexcept {
    return clock.epochSeconds + clock.localSeconds;
}

// Advances a SimulationClock by deltaSeconds while preserving full FP64 local precision for live
// micro-steps and exact 106-bit total precision across arbitrary macro and geological warps.
inline SimulationClock advanceSimulationClock(const SimulationClock& clock, double deltaSeconds) noexcept {
    if (!std::isfinite(deltaSeconds) || deltaSeconds == 0.0) {
        return clock;
    }
    SimulationClock updatedClock = clock;
    if (std::abs(deltaSeconds) >= kMacroEpochAdvanceThresholdSeconds) {
        const SimulationClock foldedEpoch = computeErrorFreeSum(updatedClock.epochSeconds, deltaSeconds);
        updatedClock.epochSeconds = foldedEpoch.epochSeconds;
        updatedClock.localSeconds += foldedEpoch.localSeconds;
    } else {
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
// at 4.5 Gyr epochs and across differing (epochSeconds, localSeconds) splits.
inline double computeSimulationClockDifferenceSeconds(const SimulationClock& endClock,
                                                      const SimulationClock& startClock) noexcept {
    if (endClock.epochSeconds == startClock.epochSeconds) {
        return endClock.localSeconds - startClock.localSeconds;
    }
    const SimulationClock normalizedEnd = normalizeSimulationClock(endClock);
    const SimulationClock normalizedStart = normalizeSimulationClock(startClock);
    const SimulationClock epochDifference =
        computeErrorFreeSum(normalizedEnd.epochSeconds, -normalizedStart.epochSeconds);
    return epochDifference.epochSeconds +
           (epochDifference.localSeconds + (normalizedEnd.localSeconds - normalizedStart.localSeconds));
}

// Exact total ordering on represented physical instants (-1 if left < right, 0 if equal, +1 if left > right).
inline int compareSimulationClocks(const SimulationClock& leftClock, const SimulationClock& rightClock) noexcept {
    if (leftClock.epochSeconds == rightClock.epochSeconds) {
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
    return compareSimulationClocks(leftClock, rightClock) == 0;
}

inline SimulationClock clampNonNegativeSimulationClock(const SimulationClock& clock) noexcept {
    if (!std::isfinite(clock.epochSeconds) || !std::isfinite(clock.localSeconds)) {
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

// Preserves a high-precision SimulationClock whenever its mirrored scalar total matches, while safely
// adopting direct legacy scalar assignments (e.g. test fixtures setting elapsedSimulationSeconds directly).
inline SimulationClock resolveSynchronizedSimulationClock(const SimulationClock& storedClock,
                                                          double mirroredTotalSeconds) noexcept {
    if (mirroredTotalSeconds != toTotalSeconds(storedClock)) {
        return makeSimulationClock(mirroredTotalSeconds);
    }
    return storedClock;
}

} // namespace derivean::simulation::time
