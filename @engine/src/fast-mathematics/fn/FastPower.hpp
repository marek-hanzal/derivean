// Bit-exact Google Highway SIMD fast power pow(base, exponent) across float and double.
// Uses extended-precision Dekker split base-2 logarithm for float32 (< 3.5e-7 max relative error
// even for extreme base^exponent combinations) and zero-division base-2 logarithm + degree-6 minimax
// 2^f for double (< 3.0e-8 max relative error), with zero FMA contraction across macOS arm64 and Windows x64.
#pragma once

#include "fast-mathematics/fn/InternalFastPowerKernels.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <type_traits>

namespace derivean::engine::fastMathematics {

namespace detail {

// Cold-path power handling negative/zero/subnormal bases, overflow/underflow, infinities, and NaNs.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] HWY_NOINLINE Vector evaluateFastPowerFallbackVector(Tag tag, Vector base, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector zero = highway::Zero(tag);
    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector half = highway::Set(tag, static_cast<LaneType>(0.5));
    const Vector infinity = highway::Inf(tag);
    const Vector quietNotANumber = highway::NaN(tag);

    const Vector absoluteBase = highway::Abs(base);
    const auto isPositiveFiniteBase = highway::And(highway::Gt(absoluteBase, zero), highway::IsFinite(absoluteBase));
    const Vector safeBase = highway::IfThenElse(isPositiveFiniteBase, absoluteBase, one);
    const Vector safeExponent = highway::IfThenElse(highway::IsFinite(exponent), exponent, zero);

    Vector magnitude;
    if constexpr (isSinglePrecision) {
        magnitude = evaluatePositivePowerFloatVector<false>(tag, safeBase, safeExponent);
    } else {
        magnitude = evaluatePositivePowerDoubleVector<false>(tag, safeBase, safeExponent);
    }

    const Vector roundedExponent = highway::Round(safeExponent);
    const auto isIntegerExponent = highway::And(highway::IsFinite(exponent), highway::Eq(exponent, roundedExponent));
    const Vector halfRounded = highway::Mul(roundedExponent, half);
    const auto isOddIntegerExponent =
        highway::And(isIntegerExponent, highway::Ne(highway::Round(halfRounded), halfRounded));

    const auto isExponentPositive = highway::Gt(exponent, zero);
    const auto isBaseZero = highway::Eq(base, zero);
    const auto isBaseNegative = highway::Lt(base, zero);
    const auto isBaseInfinite = highway::IsInf(base);
    const auto isExponentInfinite = highway::IsInf(exponent);

    Vector result = magnitude;
    result = highway::IfThenElse(isBaseZero, highway::IfThenElse(isExponentPositive, zero, infinity), result);
    result = highway::IfThenElse(isBaseInfinite, highway::IfThenElse(isExponentPositive, infinity, zero), result);
    const auto infiniteExponentResult = highway::IfThenElse(
        highway::Eq(absoluteBase, one), one,
        highway::IfThenElse(highway::Gt(absoluteBase, one), highway::IfThenElse(isExponentPositive, infinity, zero),
                            highway::IfThenElse(isExponentPositive, zero, infinity)));
    result = highway::IfThenElse(isExponentInfinite, infiniteExponentResult, result);

    result = highway::IfThenElse(highway::And(isBaseNegative, isOddIntegerExponent), highway::Neg(result), result);
    const auto invalidNegativeBase = highway::And(
        isBaseNegative, highway::And(highway::Not(isIntegerExponent),
                                     highway::And(highway::Not(isBaseInfinite), highway::Not(isExponentInfinite))));
    result = highway::IfThenElse(invalidNegativeBase, quietNotANumber, result);

    const auto isEitherNotANumber = highway::Or(highway::IsNaN(base), highway::IsNaN(exponent));
    result = highway::IfThenElse(isEitherNotANumber, quietNotANumber, result);
    return highway::IfThenElse(highway::Or(highway::Eq(exponent, zero), highway::Eq(base, one)), one, result);
}

// Fast-path power mask: true iff base in [2^-16, 2^16] and |exponent| < limit so output is strictly normal finite.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline auto isFastPowerMask(Tag tag, Vector base, Vector exponent) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const Vector fastBaseLow = highway::Set(tag, static_cast<LaneType>(1.52587890625e-05));
    const Vector fastBaseHigh = highway::Set(tag, static_cast<LaneType>(65536.0));
    const Vector fastExponentLimit =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(7.5f) : static_cast<LaneType>(60.0));
    return highway::And(highway::And(highway::Ge(base, fastBaseLow), highway::Le(base, fastBaseHigh)),
                        highway::Lt(highway::Abs(exponent), fastExponentLimit));
}

template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastPowerCoreVector(Tag tag, Vector base, Vector exponent) noexcept {
    using LaneType = hwy::HWY_NAMESPACE::TFromD<Tag>;
    if constexpr (std::is_same_v<LaneType, float>) {
        return evaluatePositivePowerFloatVector<true>(tag, base, exponent);
    } else {
        return evaluatePositivePowerDoubleVector<true>(tag, base, exponent);
    }
}

} // namespace detail

// Vector kernel for pow(base, exponent) over any Highway floating-point tag (float or double).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastPowerVector(Tag tag, Vector base, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    if (!highway::AllTrue(tag, detail::isFastPowerMask(tag, base, exponent))) [[unlikely]] {
        return detail::evaluateFastPowerFallbackVector(tag, base, exponent);
    }
    return detail::evaluateFastPowerCoreVector(tag, base, exponent);
}

[[nodiscard]] inline float evaluateFastPower(float base, float exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 1U> scalarTag;
    return highway::GetLane(
        evaluateFastPowerVector(scalarTag, highway::Set(scalarTag, base), highway::Set(scalarTag, exponent)));
}

[[nodiscard]] inline double evaluateFastPower(double base, double exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    return highway::GetLane(
        evaluateFastPowerVector(scalarTag, highway::Set(scalarTag, base), highway::Set(scalarTag, exponent)));
}

void evaluateFastPowerBatch(const float* bases, const float* exponents, float* outputs, std::size_t count) noexcept;
void evaluateFastPowerBatch(const double* bases, const double* exponents, double* outputs, std::size_t count) noexcept;
void evaluateFastPowerScalarExponentBatch(const float* bases, float exponent, float* outputs,
                                          std::size_t count) noexcept;
void evaluateFastPowerScalarExponentBatch(const double* bases, double exponent, double* outputs,
                                          std::size_t count) noexcept;

} // namespace derivean::engine::fastMathematics
