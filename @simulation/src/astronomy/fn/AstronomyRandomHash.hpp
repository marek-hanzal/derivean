#pragma once

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::simulation::astronomy {

// SplitMix64 mixing function (Steele, Lea, & Flood 2014; see docs/credits.md) for deterministic
// seed- and epoch-driven astronomical event rolls without mutable RNG state.
[[nodiscard]] constexpr std::uint64_t mixAstronomySplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] constexpr double unitDoubleFromAstronomyHash(std::uint64_t hashValue) noexcept {
    return static_cast<double>(hashValue >> 11U) * (1.0 / 9007199254740992.0);
}

struct AstronomyEpochLocation {
    std::uint64_t epochIndex = 0U;
    DoubleDoubleValue localSecondsInEpoch{};
};

// Decomposes a 106-bit geological age into an exact epoch index and sub-second intra-epoch offset
// so SimulationClock split-invariance is preserved strictly across 0..4.568+ Gyr.
[[nodiscard]] inline AstronomyEpochLocation locateAstronomyEpoch(const DoubleDoubleValue& geologicalAgeSeconds,
                                                                 double epochDurationSeconds) noexcept {
    const DoubleDoubleValue clampedAge = maximumDoubleDouble(geologicalAgeSeconds, makeDoubleDouble(0.0));
    const DoubleDoubleValue duration = makeDoubleDouble(epochDurationSeconds);
    const double rawIndex = std::floor(toDoubleValue(divideDoubleDouble(clampedAge, duration)));
    std::uint64_t epochIndex = rawIndex > 0.0 ? static_cast<std::uint64_t>(rawIndex) : 0U;
    DoubleDoubleValue localSeconds = subtractDoubleDouble(
        clampedAge, multiplyDoubleDouble(makeDoubleDouble(static_cast<double>(epochIndex)), duration));
    if (toDoubleValue(localSeconds) < 0.0 && epochIndex > 0U) {
        --epochIndex;
        localSeconds = addDoubleDouble(localSeconds, duration);
    } else if (toDoubleValue(localSeconds) >= epochDurationSeconds) {
        ++epochIndex;
        localSeconds = subtractDoubleDouble(localSeconds, duration);
    }
    return {
        .epochIndex = epochIndex,
        .localSecondsInEpoch = maximumDoubleDouble(localSeconds, makeDoubleDouble(0.0)),
    };
}

} // namespace derivean::simulation::astronomy
