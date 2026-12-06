#pragma once

#include <cstdint>

namespace derivean::simulation::math {

// SplitMix64 deterministic mixing function (Steele, Lea & Flood 2014).
inline std::uint64_t advanceSplitMix64(std::uint64_t& stateValue) noexcept {
    stateValue += 0x9E3779B97F4A7C15ULL;
    std::uint64_t mixedValue = stateValue;
    mixedValue = (mixedValue ^ (mixedValue >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixedValue = (mixedValue ^ (mixedValue >> 27U)) * 0x94D049BB133111EBULL;
    return mixedValue ^ (mixedValue >> 31U);
}

inline double convertHashToUnitInterval(std::uint64_t hashValue) noexcept {
    constexpr double inverseScale = 1.0 / 9007199254740992.0; // 2^53
    return static_cast<double>(hashValue >> 11U) * inverseScale;
}

inline double sampleDeterministicSignedUnit(std::uint64_t seedValue, std::uint64_t indexValue) noexcept {
    std::uint64_t stateValue = seedValue ^ (indexValue * 0x9E3779B97F4A7C15ULL);
    const double unitValue = convertHashToUnitInterval(advanceSplitMix64(stateValue));
    return unitValue * 2.0 - 1.0;
}

} // namespace derivean::simulation::math
