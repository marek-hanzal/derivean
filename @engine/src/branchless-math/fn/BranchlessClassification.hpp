// Portable C++23 branchless classification primitives: argmax, top-2 candidate tracking, Worley top-2 minimum
// tracking, uniform lookup-table piecewise linear interpolation, and exact unorm8 quantization.
// Credits: Warren (2012) Hacker's Delight (2nd ed.); Fog (2024) Optimizing Software in C++ (docs/credits.md).
#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::branchlessMath {

template <typename ScalarType, std::size_t TableSize>
[[nodiscard]] constexpr ScalarType piecewiseLinearLookupBranchless(const std::array<ScalarType, TableSize>& lookupTable,
                                                                   ScalarType domainStart, ScalarType domainEnd,
                                                                   ScalarType sampleValue) noexcept {
    static_assert(std::is_floating_point_v<ScalarType>, "piecewiseLinearLookupBranchless requires float or double.");
    static_assert(TableSize >= 2U, "piecewiseLinearLookupBranchless requires at least two table entries.");
    constexpr ScalarType zeroValue = static_cast<ScalarType>(0.0);
    constexpr ScalarType oneValue = static_cast<ScalarType>(1.0);
    const ScalarType domainSpan = domainEnd - domainStart;
    const bool spanIsPositive = domainSpan > zeroValue;
    const ScalarType safeSpan = spanIsPositive ? domainSpan : oneValue;
    const ScalarType normalizedFraction =
        clampFiniteBranchless((sampleValue - domainStart) / safeSpan, zeroValue, oneValue, zeroValue);
    const ScalarType scaledPosition = normalizedFraction * static_cast<ScalarType>(TableSize - 1U);
    const auto rawLowerIndex = static_cast<std::size_t>(scaledPosition);
    constexpr std::size_t maximumLowerIndex = TableSize - 2U;
    const std::size_t lowerIndex =
        selectBranchlessSize(rawLowerIndex > maximumLowerIndex, maximumLowerIndex, rawLowerIndex);
    const ScalarType interpolationWeight = scaledPosition - static_cast<ScalarType>(lowerIndex);
    const ScalarType lowerValue = lookupTable[lowerIndex];
    const ScalarType upperValue = lookupTable[lowerIndex + 1U];
    const ScalarType interpolatedValue = lowerValue + interpolationWeight * (upperValue - lowerValue);
    const ScalarType degenerateValue = (sampleValue >= domainEnd) ? lookupTable[TableSize - 1U] : lookupTable[0U];
    const bool sampleIsFinite = []<typename Value>(Value value) constexpr noexcept {
        if constexpr (std::is_same_v<Value, float>) {
            return isFiniteFloatBranchless(value);
        } else {
            return isFiniteDoubleBranchless(value);
        }
    }(sampleValue);
    const ScalarType resolvedValue = spanIsPositive ? interpolatedValue : degenerateValue;
    return sampleIsFinite ? resolvedValue : lookupTable[0U];
}

constexpr void updateMaximumCandidateBranchlessUint8Double(std::uint8_t candidateClass, double candidateScore,
                                                           std::uint8_t& winningClassInOut,
                                                           double& winningScoreInOut) noexcept {
    const bool candidateWins = candidateScore > winningScoreInOut;
    winningScoreInOut = selectBranchlessDouble(candidateWins, candidateScore, winningScoreInOut);
    winningClassInOut = selectBranchlessUint8(candidateWins, candidateClass, winningClassInOut);
}

constexpr void updateMaximumCandidateBranchlessUint8Float(std::uint8_t candidateClass, float candidateScore,
                                                          std::uint8_t& winningClassInOut,
                                                          float& winningScoreInOut) noexcept {
    const bool candidateWins = candidateScore > winningScoreInOut;
    winningScoreInOut = selectBranchlessFloat(candidateWins, candidateScore, winningScoreInOut);
    winningClassInOut = selectBranchlessUint8(candidateWins, candidateClass, winningClassInOut);
}

constexpr void updateMaximumCandidateBranchlessUint32Double(std::uint32_t candidateIndex, double candidateScore,
                                                            std::uint32_t& winningIndexInOut,
                                                            double& winningScoreInOut) noexcept {
    const bool candidateWins = candidateScore > winningScoreInOut;
    winningScoreInOut = selectBranchlessDouble(candidateWins, candidateScore, winningScoreInOut);
    winningIndexInOut = selectBranchlessUint32(candidateWins, candidateIndex, winningIndexInOut);
}

constexpr void updateMaximumCandidateBranchlessUint32Float(std::uint32_t candidateIndex, float candidateScore,
                                                           std::uint32_t& winningIndexInOut,
                                                           float& winningScoreInOut) noexcept {
    const bool candidateWins = candidateScore > winningScoreInOut;
    winningScoreInOut = selectBranchlessFloat(candidateWins, candidateScore, winningScoreInOut);
    winningIndexInOut = selectBranchlessUint32(candidateWins, candidateIndex, winningIndexInOut);
}

// Updates top-1 and distinct-class runner-up without data-dependent branches.
constexpr void updateTopTwoCandidatesBranchlessUint8Double(std::uint8_t candidateClass, double candidateScore,
                                                           std::uint8_t& winningClassInOut, double& winningScoreInOut,
                                                           std::uint8_t& runnerUpClassInOut,
                                                           double& runnerUpScoreInOut) noexcept {
    const bool beatsWinner = candidateScore > winningScoreInOut;
    const bool candidateDiffersFromWinner = candidateClass != winningClassInOut;
    const bool demoteWinnerToRunnerUp = beatsWinner & candidateDiffersFromWinner;
    const bool beatsRunnerUp = (candidateScore > runnerUpScoreInOut) & candidateDiffersFromWinner;

    const double candidateOrRunnerUpScore = selectBranchlessDouble(beatsRunnerUp, candidateScore, runnerUpScoreInOut);
    const std::uint8_t candidateOrRunnerUpClass =
        selectBranchlessUint8(beatsRunnerUp, candidateClass, runnerUpClassInOut);

    const double nextRunnerUpScore =
        selectBranchlessDouble(demoteWinnerToRunnerUp, winningScoreInOut, candidateOrRunnerUpScore);
    const std::uint8_t nextRunnerUpClass =
        selectBranchlessUint8(demoteWinnerToRunnerUp, winningClassInOut, candidateOrRunnerUpClass);

    winningScoreInOut = selectBranchlessDouble(beatsWinner, candidateScore, winningScoreInOut);
    winningClassInOut = selectBranchlessUint8(beatsWinner, candidateClass, winningClassInOut);
    runnerUpScoreInOut = nextRunnerUpScore;
    runnerUpClassInOut = nextRunnerUpClass;
}

// Updates nearest and second-nearest distances (e.g. 3D Worley cell edge distance) without branches.
constexpr void updateMinimumTwoDoublesBranchless(double candidateDistance, double& nearestDistanceInOut,
                                                 double& secondNearestDistanceInOut) noexcept {
    const bool beatsNearest = candidateDistance < nearestDistanceInOut;
    const double candidateOrSecond = selectBranchlessDouble(candidateDistance < secondNearestDistanceInOut,
                                                            candidateDistance, secondNearestDistanceInOut);
    secondNearestDistanceInOut = selectBranchlessDouble(beatsNearest, nearestDistanceInOut, candidateOrSecond);
    nearestDistanceInOut = selectBranchlessDouble(beatsNearest, candidateDistance, nearestDistanceInOut);
}

// Branchless unorm8 quantization matching std::lround(std::clamp(v, 0.0f, 1.0f) * 255.0f) bit-for-bit on all finite
// floats while mapping non-finite inputs cleanly to 0 without libm calls: scaling by 510.0f = 2 * 255.0f is exact
// relative to * 255.0f so ((uint32_t(clamped * 510.0f) + 1) >> 1) rounds half-up with zero double-rounding error.
[[nodiscard]] constexpr std::uint32_t quantizeUnorm8Branchless(float unitFraction) noexcept {
    const float clampedFraction = clampFiniteBranchless(unitFraction, 0.0f, 1.0f, 0.0f);
    return ((static_cast<std::uint32_t>(clampedFraction * 510.0f) + 1U) >> 1U) & 0xFFU;
}

} // namespace derivean::engine::branchlessMath
