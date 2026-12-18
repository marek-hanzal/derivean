#pragma once

#include "sample-time/schema/ExactSeconds.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::history {

inline constexpr std::uint64_t historyExactTimeNanosecondsPerSecond = 1'000'000'000ULL;

// Converts whole + fractional seconds [s] to ExactSeconds with nanosecond precision without truncating sub-second
// deltas.
[[nodiscard]] inline time::ExactSeconds makeExactSecondsFromWholeAndFraction(std::int64_t wholeSeconds,
                                                                             double fractionalSeconds) noexcept {
    if (!std::isfinite(fractionalSeconds)) {
        return time::ExactSeconds{wholeSeconds};
    }
    const double wholeCarry = std::floor(fractionalSeconds);
    const std::int64_t adjustedWhole = wholeSeconds + static_cast<std::int64_t>(wholeCarry);
    const double clampedFraction = std::clamp(fractionalSeconds - wholeCarry, 0.0, 1.0);
    const auto nanoseconds = static_cast<std::uint64_t>(
        std::llround(clampedFraction * static_cast<double>(historyExactTimeNanosecondsPerSecond)));
    return time::ExactSeconds::fromNormalized(adjustedWhole, nanoseconds, historyExactTimeNanosecondsPerSecond);
}

// Converts a finite floating-point physical time [s] into sub-second-accurate ExactSeconds.
[[nodiscard]] inline time::ExactSeconds makeExactSecondsFromDoubleSeconds(double totalSeconds) noexcept {
    if (!std::isfinite(totalSeconds)) {
        return time::ExactSeconds{0};
    }
    const double wholePart = std::floor(totalSeconds);
    return makeExactSecondsFromWholeAndFraction(static_cast<std::int64_t>(wholePart), totalSeconds - wholePart);
}

struct HistoryPosition {
    std::uint64_t runIdentifier = 0U;
    std::uint64_t publishSequence = 0U;
    time::ExactSeconds exactTimeSeconds{};
    std::uint32_t clockModeIdentifier = 0U;
    std::uint64_t rootIntervalIndex = 0U;
    std::uint32_t phaseIdentifier = 0U;
    std::uint32_t substepIndex = 0U;

    bool operator==(const HistoryPosition&) const = default;
};

} // namespace derivean::simulation::history
