// Portable C++23 branchless conditional selection, finite clamping, and smooth threshold primitives designed to lower
// to ARM64 csel/fcsel and x86-64 cmov/blend without pipeline-flushing conditional branches.
// Credits: Warren (2012) Hacker's Delight (2nd ed., Ch. 2); Fog (2024) Optimizing Software in C++ (docs/credits.md).
#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::branchlessMath {

template <typename... ConditionTypes>
[[nodiscard]] constexpr bool allConditionsBranchless(ConditionTypes... conditions) noexcept {
    static_assert(sizeof...(ConditionTypes) >= 1U, "allConditionsBranchless requires at least one condition.");
    return ((static_cast<std::uint32_t>(static_cast<bool>(conditions)) & ...) != 0U);
}

template <typename... ConditionTypes>
[[nodiscard]] constexpr bool anyConditionBranchless(ConditionTypes... conditions) noexcept {
    static_assert(sizeof...(ConditionTypes) >= 1U, "anyConditionBranchless requires at least one condition.");
    return ((static_cast<std::uint32_t>(static_cast<bool>(conditions)) | ...) != 0U);
}

[[nodiscard]] constexpr bool isFiniteFloatBranchless(float sampleValue) noexcept {
    constexpr std::uint32_t exponentFieldMask = 0x7F800000U;
    return (std::bit_cast<std::uint32_t>(sampleValue) & exponentFieldMask) != exponentFieldMask;
}

[[nodiscard]] constexpr bool isFiniteDoubleBranchless(double sampleValue) noexcept {
    constexpr std::uint64_t exponentFieldMask = 0x7FF0000000000000ULL;
    return (std::bit_cast<std::uint64_t>(sampleValue) & exponentFieldMask) != exponentFieldMask;
}

[[nodiscard]] constexpr float selectBranchlessFloat(bool condition, float whenTrueValue,
                                                    float whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr double selectBranchlessDouble(bool condition, double whenTrueValue,
                                                      double whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr std::uint32_t selectBranchlessUint32(bool condition, std::uint32_t whenTrueValue,
                                                             std::uint32_t whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr std::uint64_t selectBranchlessUint64(bool condition, std::uint64_t whenTrueValue,
                                                             std::uint64_t whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr std::int32_t selectBranchlessInt32(bool condition, std::int32_t whenTrueValue,
                                                           std::int32_t whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr std::uint8_t selectBranchlessUint8(bool condition, std::uint8_t whenTrueValue,
                                                           std::uint8_t whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr std::size_t selectBranchlessSize(bool condition, std::size_t whenTrueValue,
                                                         std::size_t whenFalseValue) noexcept {
    return condition ? whenTrueValue : whenFalseValue;
}

[[nodiscard]] constexpr float minimumBranchlessFloat(float firstValue, float secondValue) noexcept {
    return selectBranchlessFloat(secondValue < firstValue, secondValue, firstValue);
}

[[nodiscard]] constexpr float maximumBranchlessFloat(float firstValue, float secondValue) noexcept {
    return selectBranchlessFloat(firstValue < secondValue, secondValue, firstValue);
}

[[nodiscard]] constexpr double minimumBranchlessDouble(double firstValue, double secondValue) noexcept {
    return selectBranchlessDouble(secondValue < firstValue, secondValue, firstValue);
}

[[nodiscard]] constexpr double maximumBranchlessDouble(double firstValue, double secondValue) noexcept {
    return selectBranchlessDouble(firstValue < secondValue, secondValue, firstValue);
}

[[nodiscard]] constexpr float clampBranchlessFloat(float sampleValue, float minimumValue, float maximumValue) noexcept {
    const float boundedLowValue = selectBranchlessFloat(sampleValue < minimumValue, minimumValue, sampleValue);
    return selectBranchlessFloat(maximumValue < boundedLowValue, maximumValue, boundedLowValue);
}

[[nodiscard]] constexpr double clampBranchlessDouble(double sampleValue, double minimumValue,
                                                     double maximumValue) noexcept {
    const double boundedLowValue = selectBranchlessDouble(sampleValue < minimumValue, minimumValue, sampleValue);
    return selectBranchlessDouble(maximumValue < boundedLowValue, maximumValue, boundedLowValue);
}

[[nodiscard]] constexpr float clampFiniteBranchless(float sampleValue, float minimumValue, float maximumValue,
                                                    float fallbackValue = 0.0f) noexcept {
    const bool sampleIsFinite = isFiniteFloatBranchless(sampleValue);
    const float clampedValue = clampBranchlessFloat(sampleValue, minimumValue, maximumValue);
    return selectBranchlessFloat(sampleIsFinite, clampedValue, fallbackValue);
}

[[nodiscard]] constexpr double clampFiniteBranchless(double sampleValue, double minimumValue, double maximumValue,
                                                     double fallbackValue = 0.0) noexcept {
    const bool sampleIsFinite = isFiniteDoubleBranchless(sampleValue);
    const double clampedValue = clampBranchlessDouble(sampleValue, minimumValue, maximumValue);
    return selectBranchlessDouble(sampleIsFinite, clampedValue, fallbackValue);
}

[[nodiscard]] constexpr float sanitizeFiniteBranchlessFloat(float sampleValue, float fallbackValue = 0.0f) noexcept {
    return selectBranchlessFloat(isFiniteFloatBranchless(sampleValue), sampleValue, fallbackValue);
}

[[nodiscard]] constexpr double sanitizeFiniteBranchlessDouble(double sampleValue, double fallbackValue = 0.0) noexcept {
    return selectBranchlessDouble(isFiniteDoubleBranchless(sampleValue), sampleValue, fallbackValue);
}

[[nodiscard]] constexpr float sanitizeNonNegativeBranchlessFloat(float sampleValue) noexcept {
    const bool positiveAndFinite = isFiniteFloatBranchless(sampleValue) & (sampleValue > 0.0f);
    return selectBranchlessFloat(positiveAndFinite, sampleValue, 0.0f);
}

[[nodiscard]] constexpr double sanitizeNonNegativeBranchlessDouble(double sampleValue) noexcept {
    const bool positiveAndFinite = isFiniteDoubleBranchless(sampleValue) & (sampleValue > 0.0);
    return selectBranchlessDouble(positiveAndFinite, sampleValue, 0.0);
}

[[nodiscard]] constexpr float stepThresholdBranchless(float thresholdValue, float sampleValue) noexcept {
    return selectBranchlessFloat(sampleValue >= thresholdValue, 1.0f, 0.0f);
}

[[nodiscard]] constexpr double stepThresholdBranchless(double thresholdValue, double sampleValue) noexcept {
    return selectBranchlessDouble(sampleValue >= thresholdValue, 1.0, 0.0);
}

[[nodiscard]] constexpr float evaluateHermiteSmoothStepBranchless(float edgeStartValue, float edgeEndValue,
                                                                  float sampleValue) noexcept {
    const bool sampleIsFinite = isFiniteFloatBranchless(sampleValue);
    const float edgeSpan = edgeEndValue - edgeStartValue;
    const bool spanIsPositive = edgeSpan > 0.0f;
    const float safeEdgeSpan = selectBranchlessFloat(spanIsPositive, edgeSpan, 1.0f);
    const float normalizedFraction = clampBranchlessFloat((sampleValue - edgeStartValue) / safeEdgeSpan, 0.0f, 1.0f);
    const float hermiteValue = normalizedFraction * normalizedFraction * (3.0f - 2.0f * normalizedFraction);
    const float degenerateStepValue = stepThresholdBranchless(edgeEndValue, sampleValue);
    const float finiteResult = selectBranchlessFloat(spanIsPositive, hermiteValue, degenerateStepValue);
    return selectBranchlessFloat(sampleIsFinite, finiteResult, 0.0f);
}

[[nodiscard]] constexpr double evaluateHermiteSmoothStepBranchless(double edgeStartValue, double edgeEndValue,
                                                                   double sampleValue) noexcept {
    const bool sampleIsFinite = isFiniteDoubleBranchless(sampleValue);
    const double edgeSpan = edgeEndValue - edgeStartValue;
    const bool spanIsPositive = edgeSpan > 0.0;
    const double safeEdgeSpan = selectBranchlessDouble(spanIsPositive, edgeSpan, 1.0);
    const double normalizedFraction = clampBranchlessDouble((sampleValue - edgeStartValue) / safeEdgeSpan, 0.0, 1.0);
    const double hermiteValue = normalizedFraction * normalizedFraction * (3.0 - 2.0 * normalizedFraction);
    const double degenerateStepValue = stepThresholdBranchless(edgeEndValue, sampleValue);
    const double finiteResult = selectBranchlessDouble(spanIsPositive, hermiteValue, degenerateStepValue);
    return selectBranchlessDouble(sampleIsFinite, finiteResult, 0.0);
}

} // namespace derivean::engine::branchlessMath
