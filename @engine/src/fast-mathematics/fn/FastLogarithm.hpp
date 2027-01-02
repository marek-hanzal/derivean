// Bit-exact Google Highway SIMD fast natural logarithm across float and double.
// Uses [sqrt(0.5), sqrt(2)) odd Remez in s = (m - 1) / (m + 1) for float (< 1.5e-7 max error) and
// zero-division [2/3, 4/3) degree-11 Remez in x = m - 1 for double (< 2.0e-10 max error), exact ln(1) = 0.
#pragma once

#include "fast-mathematics/constant/FastExponentialConstants.hpp"
#include "fast-mathematics/constant/FastLogarithmConstants.hpp"
#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::fastMathematics {

namespace detail {

// Extracts integer binary exponent and normalized mantissa via normalizationOffset.
template <std::uint64_t normalizationOffset, class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
inline void reduceNormalPositiveLogarithmWithOffsetBitExact(Tag tag, Vector normalPositiveValue,
                                                            Vector& integerExponentFloatOut,
                                                            Vector& mantissaOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    using UnsignedLane = hwy::MakeUnsigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;
    const highway::Rebind<UnsignedLane, Tag> unsignedTag;

    constexpr SignedLane exponentBiasScalar = isSinglePrecision
                                                  ? static_cast<SignedLane>(constants::ieeeExponentBiasFloat)
                                                  : static_cast<SignedLane>(constants::ieeeExponentBiasDouble);
    constexpr int mantissaBitWidth =
        isSinglePrecision ? constants::ieeeMantissaBitsFloat : constants::ieeeMantissaBitsDouble;

    const auto rawBits = highway::BitCast(unsignedTag, normalPositiveValue);
    const auto biasedBits =
        highway::Add(rawBits, highway::Set(unsignedTag, static_cast<UnsignedLane>(normalizationOffset)));
    const auto shiftedExponent = highway::BitCast(signedTag, highway::ShiftRight<mantissaBitWidth>(biasedBits));
    const auto integerExponentSigned = highway::Sub(shiftedExponent, highway::Set(signedTag, exponentBiasScalar));
    const auto normalizedMantissaBits = highway::Sub(
        rawBits, highway::ShiftLeft<mantissaBitWidth>(highway::BitCast(unsignedTag, integerExponentSigned)));

    integerExponentFloatOut = convertSmallSignedIntegerToFloatingPointBitExact(tag, integerExponentSigned);
    mantissaOut = highway::BitCast(tag, normalizedMantissaBits);
}

// Extracts integer binary exponent and mantissa handling positive subnormals identically on all targets.
template <std::uint64_t normalizationOffset, class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
inline void reducePositiveLogarithmWithOffsetBitExact(Tag tag, Vector positiveValue, Vector& integerExponentFloatOut,
                                                      Vector& mantissaOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector minimumNormal =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::minimumNormalFloat)
                                            : static_cast<LaneType>(constants::minimumNormalDouble));
    const Vector subnormalScale =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::subnormalScaleMultiplierFloat)
                                            : static_cast<LaneType>(constants::subnormalScaleMultiplierDouble));
    const Vector subnormalCorrection =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::subnormalExponentCorrectionFloat)
                                            : static_cast<LaneType>(constants::subnormalExponentCorrectionDouble));

    const auto isSubnormal = highway::Lt(positiveValue, minimumNormal);
    const Vector normalizedValue =
        highway::IfThenElse(isSubnormal, highway::Mul(positiveValue, subnormalScale), positiveValue);
    const Vector exponentCorrection = highway::IfThenElseZero(isSubnormal, subnormalCorrection);

    Vector rawExponentFloat{};
    reduceNormalPositiveLogarithmWithOffsetBitExact<normalizationOffset>(tag, normalizedValue, rawExponentFloat,
                                                                         mantissaOut);
    integerExponentFloatOut = highway::Add(rawExponentFloat, exponentCorrection);
}

// Zero-division Estrin degree-11 Remez polynomial for ln(mantissa) on mantissa in [2/3, 4/3).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateMantissaNaturalLogarithmZeroDivisionBitExact(Tag tag, Vector mantissa) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;

    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector offset = highway::Sub(mantissa, one);
    const Vector offsetSquared = highway::Mul(offset, offset);
    const Vector offsetFourth = highway::Mul(offsetSquared, offsetSquared);
    const Vector offsetEighth = highway::Mul(offsetFourth, offsetFourth);

    const Vector pairZero = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientThree)), offset,
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientTwo)));
    const Vector pairOne = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientFive)), offset,
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientFour)));
    const Vector pairTwo = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientSeven)), offset,
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientSix)));
    const Vector pairThree = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientNine)), offset,
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientEight)));
    const Vector pairFour = multiplyAddBitExact(
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientEleven)), offset,
        highway::Set(tag, static_cast<LaneType>(constants::logarithmPolynomialCoefficientTen)));

    const Vector lowQuad = multiplyAddBitExact(pairOne, offsetSquared, pairZero);
    const Vector middleQuad = multiplyAddBitExact(pairThree, offsetSquared, pairTwo);
    const Vector polynomialTail =
        multiplyAddBitExact(pairFour, offsetEighth, multiplyAddBitExact(middleQuad, offsetFourth, lowQuad));
    return multiplyAddBitExact(offsetSquared, polynomialTail, offset);
}

// Fast-path natural logarithm mask: true iff every lane is positive normal finite.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline auto isFastNaturalLogarithmMask(Tag tag, Vector value) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const Vector minimumNormal =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::minimumNormalFloat)
                                            : static_cast<LaneType>(constants::minimumNormalDouble));
    return highway::And(highway::Ge(value, minimumNormal), highway::Lt(value, highway::Inf(tag)));
}

// Evaluates ln(mantissa) for float via 3-term odd Remez polynomial in s = (m - 1) / (m + 1) on [sqrt(0.5), sqrt(2))
// and for double via zero-division degree-11 Remez polynomial in x = m - 1 on [2/3, 4/3).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateMantissaNaturalLogarithmBitExact(Tag tag, Vector mantissa) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    if constexpr (std::is_same_v<LaneType, float>) {
        const Vector one = highway::Set(tag, 1.0f);
        const Vector two = highway::Set(tag, 2.0f);
        const Vector ratio = highway::Div(highway::Sub(mantissa, one), highway::Add(mantissa, one));
        const Vector ratioSquared = highway::Mul(ratio, ratio);
        const Vector ratioFourth = highway::Mul(ratioSquared, ratioSquared);
        const Vector pairZero =
            multiplyAddBitExact(highway::Set(tag, constants::logarithmOddCoefficientTwoFloat), ratioSquared,
                                highway::Set(tag, constants::logarithmOddCoefficientOneFloat));
        const Vector polynomial =
            multiplyAddBitExact(highway::Set(tag, constants::logarithmOddCoefficientThreeFloat), ratioFourth, pairZero);
        return multiplyAddBitExact(highway::Mul(ratio, ratioSquared), polynomial, highway::Mul(two, ratio));
    } else {
        return evaluateMantissaNaturalLogarithmZeroDivisionBitExact(tag, mantissa);
    }
}

// Branchless fast-path natural logarithm for strictly positive normal finite inputs.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastNaturalLogarithmCoreVector(Tag tag, Vector value) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    constexpr std::uint64_t normalizationOffset =
        isSinglePrecision ? static_cast<std::uint64_t>(constants::logarithmSquareRootHalfOffsetFloat)
                          : constants::logarithmTwoThirdsOffsetDouble;

    const Vector naturalLogarithmOfTwoHigh =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoHighFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoHighDouble));
    const Vector naturalLogarithmOfTwoLow =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoLowFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoLowDouble));

    Vector integerExponentFloat{};
    Vector mantissa{};
    reduceNormalPositiveLogarithmWithOffsetBitExact<normalizationOffset>(tag, value, integerExponentFloat, mantissa);
    const Vector mantissaLogarithm = evaluateMantissaNaturalLogarithmBitExact(tag, mantissa);
    const Vector lowContribution =
        multiplyAddBitExact(integerExponentFloat, naturalLogarithmOfTwoLow, mantissaLogarithm);
    return multiplyAddBitExact(integerExponentFloat, naturalLogarithmOfTwoHigh, lowContribution);
}

// Cold-path natural logarithm handling subnormals, zero, negative values, infinities, and NaNs.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] HWY_NOINLINE Vector evaluateFastNaturalLogarithmFallbackVector(Tag tag, Vector value) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    constexpr std::uint64_t normalizationOffset =
        isSinglePrecision ? static_cast<std::uint64_t>(constants::logarithmSquareRootHalfOffsetFloat)
                          : constants::logarithmTwoThirdsOffsetDouble;

    const Vector zero = highway::Zero(tag);
    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector naturalLogarithmOfTwoHigh =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoHighFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoHighDouble));
    const Vector naturalLogarithmOfTwoLow =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::naturalLogarithmOfTwoLowFloat)
                                            : static_cast<LaneType>(constants::naturalLogarithmOfTwoLowDouble));

    const auto isPositiveFinite = highway::And(highway::Gt(value, zero), highway::IsFinite(value));
    const Vector safeValue = highway::IfThenElse(isPositiveFinite, value, one);

    Vector integerExponentFloat{};
    Vector mantissa{};
    reducePositiveLogarithmWithOffsetBitExact<normalizationOffset>(tag, safeValue, integerExponentFloat, mantissa);
    const Vector mantissaLogarithm = evaluateMantissaNaturalLogarithmBitExact(tag, mantissa);
    const Vector lowContribution =
        multiplyAddBitExact(integerExponentFloat, naturalLogarithmOfTwoLow, mantissaLogarithm);
    Vector result = multiplyAddBitExact(integerExponentFloat, naturalLogarithmOfTwoHigh, lowContribution);
    result = highway::IfThenElse(highway::Eq(value, zero), highway::Neg(highway::Inf(tag)), result);
    result =
        highway::IfThenElse(highway::And(highway::IsInf(value), highway::Gt(value, zero)), highway::Inf(tag), result);
    return highway::IfThenElse(highway::Or(highway::Lt(value, zero), highway::IsNaN(value)), highway::NaN(tag), result);
}

} // namespace detail

// Vector kernel for ln(value) over any Highway floating-point tag (float or double).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastNaturalLogarithmVector(Tag tag, Vector value) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    if (!highway::AllTrue(tag, detail::isFastNaturalLogarithmMask(tag, value))) [[unlikely]] {
        return detail::evaluateFastNaturalLogarithmFallbackVector(tag, value);
    }
    return detail::evaluateFastNaturalLogarithmCoreVector(tag, value);
}

[[nodiscard]] inline float evaluateFastNaturalLogarithm(float value) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 1U> scalarTag;
    return highway::GetLane(evaluateFastNaturalLogarithmVector(scalarTag, highway::Set(scalarTag, value)));
}

[[nodiscard]] inline double evaluateFastNaturalLogarithm(double value) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    return highway::GetLane(evaluateFastNaturalLogarithmVector(scalarTag, highway::Set(scalarTag, value)));
}

void evaluateFastNaturalLogarithmBatch(const float* values, float* outputs, std::size_t count) noexcept;
void evaluateFastNaturalLogarithmBatch(const double* values, double* outputs, std::size_t count) noexcept;

} // namespace derivean::engine::fastMathematics
