#pragma once

#include "history/schema/HistoryPosition.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

#include <cmath>
#include <compare>
#include <cstdint>

namespace derivean::engine::liveSurfaceTime {

// High-precision absolute planetary timestamp preserving sub-nanosecond Day-Time deltas even at 4.568 Gyr
// (1.44e17 s, where IEEE-754 double ULP degrades to 16 s).
struct ExactLiveSurfaceTimestamp {
    std::int64_t wholeSeconds = 0;
    double fractionalSeconds = 0.0; // Normalized to [0.0, 1.0).

    [[nodiscard]] bool operator==(const ExactLiveSurfaceTimestamp&) const noexcept = default;

    [[nodiscard]] std::partial_ordering operator<=>(const ExactLiveSurfaceTimestamp& other) const noexcept {
        if (wholeSeconds != other.wholeSeconds) {
            return wholeSeconds <=> other.wholeSeconds;
        }
        return fractionalSeconds <=> other.fractionalSeconds;
    }

    [[nodiscard]] double approximateTotalSeconds() const noexcept {
        return static_cast<double>(wholeSeconds) + fractionalSeconds;
    }

    [[nodiscard]] simulation::time::ExactSeconds toExactSeconds() const noexcept {
        return simulation::history::makeExactSecondsFromWholeAndFraction(wholeSeconds, fractionalSeconds);
    }
};

[[nodiscard]] inline ExactLiveSurfaceTimestamp normalizeLiveSurfaceTimestamp(std::int64_t wholeSeconds,
                                                                             double fractionalSeconds) noexcept {
    if (!std::isfinite(fractionalSeconds)) {
        return ExactLiveSurfaceTimestamp{wholeSeconds, 0.0};
    }
    const double wholeCarry = std::floor(fractionalSeconds);
    const std::int64_t adjustedWhole = wholeSeconds + static_cast<std::int64_t>(wholeCarry);
    double remainder = fractionalSeconds - wholeCarry;
    if (remainder < 0.0) {
        remainder = 0.0;
    } else if (remainder >= 1.0) {
        return ExactLiveSurfaceTimestamp{adjustedWhole + 1, 0.0};
    }
    return ExactLiveSurfaceTimestamp{adjustedWhole, remainder};
}

[[nodiscard]] inline ExactLiveSurfaceTimestamp makeLiveSurfaceTimestampFromExactSeconds(
    const simulation::time::ExactSeconds& exactSeconds, double additionalSeconds = 0.0) noexcept {
    const double exactFraction = exactSeconds.fractionalDenominator > 0U
                                     ? (static_cast<double>(exactSeconds.fractionalNumerator) /
                                        static_cast<double>(exactSeconds.fractionalDenominator))
                                     : 0.0;
    return normalizeLiveSurfaceTimestamp(exactSeconds.wholeSeconds, exactFraction + additionalSeconds);
}

[[nodiscard]] inline ExactLiveSurfaceTimestamp advanceLiveSurfaceTimestamp(const ExactLiveSurfaceTimestamp& base,
                                                                           double deltaSeconds) noexcept {
    return normalizeLiveSurfaceTimestamp(base.wholeSeconds, base.fractionalSeconds + deltaSeconds);
}

[[nodiscard]] inline double liveSurfaceTimestampDifferenceSeconds(const ExactLiveSurfaceTimestamp& later,
                                                                  const ExactLiveSurfaceTimestamp& earlier) noexcept {
    return static_cast<double>(later.wholeSeconds - earlier.wholeSeconds) +
           (later.fractionalSeconds - earlier.fractionalSeconds);
}

[[nodiscard]] inline std::int64_t computeLiveSurfaceThermalBucketIndex(const ExactLiveSurfaceTimestamp& timestamp,
                                                                       double coolingBucketSeconds) noexcept {
    return static_cast<std::int64_t>(std::floor(timestamp.approximateTotalSeconds() / coolingBucketSeconds));
}

} // namespace derivean::engine::liveSurfaceTime
