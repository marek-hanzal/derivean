// Bit-exact Google Highway SIMD fast exponential (base e and base 2) across float and double.
// Maximum relative error: < 1.5e-7 (float), < 4.0e-9 (double) across the full normal range.
// Zero FMA contraction and identical lane-by-lane IEEE-754 operations across macOS arm64 and Windows x64.
#pragma once

#include "fast-mathematics/constant/FastExponentialConstants.hpp"
#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <type_traits>

namespace derivean::engine::fastMathematics {

namespace detail {

// Shared degree-6 Remez polynomial P(r) = 1 + r + r^2 * Q(r) for exp(r) on [-ln(2)/2, ln(2)/2].
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateReducedExponentialPolynomialBitExact(Tag tag, Vector reduced) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector reducedSquared = highway::Mul(reduced, reduced);
    const Vector reducedFourth = highway::Mul(reducedSquared, reducedSquared);
    const Vector pairZero =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::exponentialCoefficientThree)), reduced,
                            highway::Set(tag, static_cast<LaneType>(constants::exponentialCoefficientTwo)));
    const Vector pairOne =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::exponentialCoefficientFive)), reduced,
                            highway::Set(tag, static_cast<LaneType>(constants::exponentialCoefficientFour)));
    const Vector polynomialTail =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::exponentialCoefficientSix)),
                            reducedFourth, multiplyAddBitExact(pairOne, reducedSquared, pairZero));
    return multiplyAddBitExact(polynomialTail, reducedSquared, highway::Add(one, reduced));
}

// Shared Cody-Waite base-e range reduction and polynomial evaluation returning exp(r) and integer k.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>,
          class SignedVector = hwy::HWY_NAMESPACE::Vec<
              hwy::HWY_NAMESPACE::Rebind<hwy::MakeSigned<hwy::HWY_NAMESPACE::TFromD<Tag>>, Tag>>>
inline void reduceAndEvaluateExponentialPartsBitExact(Tag tag, Vector exponent, Vector& polynomialOut,
                                                      SignedVector& integerPartSignedOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;

    const Vector roundingShifter =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::roundingShifterFloat)
                                            : static_cast<LaneType>(constants::roundingShifterDouble));
    const Vector inverseNaturalLogarithmOfTwo =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::inverseNaturalLogarithmOfTwoFloat)
                                            : static_cast<LaneType>(constants::inverseNaturalLogarithmOfTwoDouble));
    const Vector naturalLogarithmOfTwoHigh =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoHighFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoHighDouble));
    const Vector naturalLogarithmOfTwoLow =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoLowFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoLowDouble));

    const Vector scaled = highway::Mul(exponent, inverseNaturalLogarithmOfTwo);
    const Vector shifted = highway::Add(scaled, roundingShifter);
    const Vector integerPartFloat = highway::Sub(shifted, roundingShifter);
    integerPartSignedOut =
        highway::Sub(highway::BitCast(signedTag, shifted), highway::BitCast(signedTag, roundingShifter));

    const Vector reducedFirst = negateMultiplyAddBitExact(integerPartFloat, naturalLogarithmOfTwoHigh, exponent);
    const Vector reduced = negateMultiplyAddBitExact(integerPartFloat, naturalLogarithmOfTwoLow, reducedFirst);
    polynomialOut = evaluateReducedExponentialPolynomialBitExact(tag, reduced);
}

// Cold-path exponential handling subnormals, underflow, overflow, infinities, and NaNs.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] HWY_NOINLINE Vector evaluateFastExponentialFallbackVector(Tag tag, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;

    const Vector zero = highway::Zero(tag);
    const Vector underflowBound =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::exponentialUnderflowBoundFloat)
                                            : static_cast<LaneType>(constants::exponentialUnderflowBoundDouble));
    const Vector overflowBound =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::exponentialOverflowBoundFloat)
                                            : static_cast<LaneType>(constants::exponentialOverflowBoundDouble));

    const auto isNotANumber = highway::IsNaN(exponent);
    const Vector finiteExponent = highway::IfThenElse(isNotANumber, zero, exponent);
    const Vector clampedExponent = clampBitExact(finiteExponent, underflowBound, overflowBound);

    Vector polynomial{};
    auto integerPartSigned = highway::Zero(signedTag);
    reduceAndEvaluateExponentialPartsBitExact(tag, clampedExponent, polynomial, integerPartSigned);

    Vector result = reconstructPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
    result = highway::IfThenElseZero(highway::Gt(exponent, underflowBound), result);
    result = highway::IfThenElse(highway::Ge(exponent, overflowBound), highway::Inf(tag), result);
    return highway::IfThenElse(isNotANumber, exponent, result);
}

// Shared degree-6 Remez polynomial 2^f on [-0.5, 0.5] (max error 1.95e-9, exact 2^0 = 1).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateBaseTwoExponentialPolynomialBitExact(Tag tag, Vector fractionalPart) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector fractionSquared = highway::Mul(fractionalPart, fractionalPart);
    const Vector fractionFourth = highway::Mul(fractionSquared, fractionSquared);
    const Vector pairZero = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientOne)), fractionalPart, one);
    const Vector pairOne = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientThree)), fractionalPart,
        highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientTwo)));
    const Vector pairTwo = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientFive)), fractionalPart,
        highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientFour)));
    const Vector highGroup =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::baseTwoExponentialCoefficientSix)),
                            fractionSquared, pairTwo);
    const Vector lowGroup = multiplyAddBitExact(pairOne, fractionSquared, pairZero);
    return multiplyAddBitExact(highGroup, fractionFourth, lowGroup);
}

// Fast-path exponential mask: true iff |exponent| < fastPathBound (strictly normal finite output).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline auto isFastExponentialMask(Tag tag, Vector exponent) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const Vector fastPathBound =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::exponentialFastPathBoundFloat)
                                            : static_cast<LaneType>(constants::exponentialFastPathBoundDouble));
    return highway::Lt(highway::Abs(exponent), fastPathBound);
}

// Branchless fast-path exponential for strictly normal finite arguments.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastExponentialCoreVector(Tag tag, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using SignedLane = hwy::MakeSigned<highway::TFromD<Tag>>;
    const highway::Rebind<SignedLane, Tag> signedTag;
    Vector polynomial{};
    auto integerPartSigned = highway::Zero(signedTag);
    reduceAndEvaluateExponentialPartsBitExact(tag, exponent, polynomial, integerPartSigned);
    return reconstructNormalPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
}

} // namespace detail

// Vector kernel for exp(exponent) over any Highway floating-point tag (float or double).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastExponentialVector(Tag tag, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    if (!highway::AllTrue(tag, detail::isFastExponentialMask(tag, exponent))) [[unlikely]] {
        return detail::evaluateFastExponentialFallbackVector(tag, exponent);
    }
    return detail::evaluateFastExponentialCoreVector(tag, exponent);
}

[[nodiscard]] inline float evaluateFastExponential(float exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 1U> scalarTag;
    return highway::GetLane(evaluateFastExponentialVector(scalarTag, highway::Set(scalarTag, exponent)));
}

[[nodiscard]] inline double evaluateFastExponential(double exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    return highway::GetLane(evaluateFastExponentialVector(scalarTag, highway::Set(scalarTag, exponent)));
}

void evaluateFastExponentialBatch(const float* exponents, float* outputs, std::size_t count) noexcept;
void evaluateFastExponentialBatch(const double* exponents, double* outputs, std::size_t count) noexcept;

} // namespace derivean::engine::fastMathematics
