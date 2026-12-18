#pragma once

#include "history/schema/HistoryPosition.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

#include <cmath>
#include <compare>
#include <cstdint>

namespace derivean::engine::surfaceBolides {

// High-precision absolute planetary timestamp preserving sub-nanosecond Day-Time deltas even at 4.568 Gyr
// (1.44e17 s, where IEEE-754 double ULP degrades to 16 s).
struct ExactBolideTimestamp {
    std::int64_t wholeSeconds = 0;
    double fractionalSeconds = 0.0; // Normalized to [0.0, 1.0).

    [[nodiscard]] bool operator==(const ExactBolideTimestamp&) const noexcept = default;

    [[nodiscard]] std::partial_ordering operator<=>(const ExactBolideTimestamp& other) const noexcept {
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

[[nodiscard]] inline ExactBolideTimestamp normalizeBolideTimestamp(std::int64_t wholeSeconds,
                                                                   double fractionalSeconds) noexcept {
    if (!std::isfinite(fractionalSeconds)) {
        return ExactBolideTimestamp{wholeSeconds, 0.0};
    }
    const double wholeCarry = std::floor(fractionalSeconds);
    const std::int64_t adjustedWhole = wholeSeconds + static_cast<std::int64_t>(wholeCarry);
    double remainder = fractionalSeconds - wholeCarry;
    if (remainder < 0.0) {
        remainder = 0.0;
    } else if (remainder >= 1.0) {
        return ExactBolideTimestamp{adjustedWhole + 1, 0.0};
    }
    return ExactBolideTimestamp{adjustedWhole, remainder};
}

[[nodiscard]] inline ExactBolideTimestamp makeBolideTimestampFromExactSeconds(
    const simulation::time::ExactSeconds& exactSeconds, double additionalSeconds = 0.0) noexcept {
    const double exactFraction = exactSeconds.fractionalDenominator > 0U
                                     ? (static_cast<double>(exactSeconds.fractionalNumerator) /
                                        static_cast<double>(exactSeconds.fractionalDenominator))
                                     : 0.0;
    return normalizeBolideTimestamp(exactSeconds.wholeSeconds, exactFraction + additionalSeconds);
}

[[nodiscard]] inline ExactBolideTimestamp advanceBolideTimestamp(const ExactBolideTimestamp& base,
                                                                 double deltaSeconds) noexcept {
    return normalizeBolideTimestamp(base.wholeSeconds, base.fractionalSeconds + deltaSeconds);
}

[[nodiscard]] inline double bolideTimestampDifferenceSeconds(const ExactBolideTimestamp& later,
                                                             const ExactBolideTimestamp& earlier) noexcept {
    return static_cast<double>(later.wholeSeconds - earlier.wholeSeconds) +
           (later.fractionalSeconds - earlier.fractionalSeconds);
}

} // namespace derivean::engine::surfaceBolides
