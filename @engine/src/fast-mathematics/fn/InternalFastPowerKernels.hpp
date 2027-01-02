// Internal positive-base power kernels for bit-exact Google Highway fastPower across float and double.
// float32 uses extended ~35-bit Dekker split arithmetic on exponent * log2(base);
// double uses zero-division [2/3, 4/3) base-2 logarithm + degree-6 minimax 2^f.
#pragma once

#include "fast-mathematics/constant/FastExponentialConstants.hpp"
#include "fast-mathematics/constant/FastLogarithmConstants.hpp"
#include "fast-mathematics/fn/FastExponential.hpp"
#include "fast-mathematics/fn/FastLogarithm.hpp"
#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

#include <hwy/highway.h>

#include <cstdint>

namespace derivean::engine::fastMathematics::detail {

// Computes split base-2 logarithm (high + low) for float32 from pre-reduced integerExponentFloat and mantissa.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
inline void evaluateSplitBaseTwoLogarithmFloatVector(Tag tag, Vector integerExponentFloat, Vector mantissa,
                                                     Vector& logarithmHighOut, Vector& logarithmLowOut,
                                                     Vector& logarithmEstimateOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::Rebind<std::uint32_t, Tag> unsignedTag;
    const Vector one = highway::Set(tag, 1.0f);
    const auto splitMask = highway::Set(unsignedTag, constants::dekkerSplitMaskFloat);
    const auto maskTwelveBits = [&](Vector input) noexcept -> Vector {
        return highway::BitCast(tag, highway::And(highway::BitCast(unsignedTag, input), splitMask));
    };

    const Vector numerator = highway::Sub(mantissa, one);
    // For mantissa in [sqrt(0.5), sqrt(2)), v = 1 + mantissa has v - 1 exact, so mantissa - (v - 1) is the exact error.
    const Vector denominator = highway::Add(mantissa, one);
    const Vector denominatorError = highway::Sub(mantissa, highway::Sub(denominator, one));

    const Vector inverseDenominator = highway::Div(one, denominator);
    const Vector ratio = highway::Mul(numerator, inverseDenominator);
    const Vector ratioHigh = maskTwelveBits(ratio);
    const Vector denominatorHigh = maskTwelveBits(denominator);
    const Vector denominatorLow = highway::Add(highway::Sub(denominator, denominatorHigh), denominatorError);
    const Vector ratioResidual = negateMultiplyAddBitExact(
        ratioHigh, denominatorLow, negateMultiplyAddBitExact(ratioHigh, denominatorHigh, numerator));
    const Vector ratioLow = highway::Mul(ratioResidual, inverseDenominator);

    const Vector ratioSquared = highway::Mul(ratio, ratio);
    const Vector ratioFourth = highway::Mul(ratioSquared, ratioSquared);
    const Vector pairZero =
        multiplyAddBitExact(highway::Set(tag, constants::baseTwoLogarithmCoefficientTwoFloat), ratioSquared,
                            highway::Set(tag, constants::baseTwoLogarithmCoefficientOneFloat));
    const Vector pairOne =
        multiplyAddBitExact(highway::Set(tag, constants::baseTwoLogarithmCoefficientFourFloat), ratioSquared,
                            highway::Set(tag, constants::baseTwoLogarithmCoefficientThreeFloat));
    const Vector remainderPolynomial =
        highway::Mul(highway::Mul(ratio, ratioSquared), multiplyAddBitExact(pairOne, ratioFourth, pairZero));

    const Vector twoOverNaturalLogarithmOfTwoHigh = highway::Set(tag, constants::twoOverNaturalLogarithmOfTwoHighFloat);
    const Vector twoOverNaturalLogarithmOfTwoLow = highway::Set(tag, constants::twoOverNaturalLogarithmOfTwoLowFloat);
    const Vector leadingProduct = highway::Mul(twoOverNaturalLogarithmOfTwoHigh, ratioHigh);
    const Vector trailingProduct =
        highway::Add(highway::Add(highway::Mul(twoOverNaturalLogarithmOfTwoHigh, ratioLow),
                                  highway::Mul(twoOverNaturalLogarithmOfTwoLow, ratioHigh)),
                     highway::Add(highway::Mul(twoOverNaturalLogarithmOfTwoLow, ratioLow), remainderPolynomial));

    Vector logarithmSumHigh{};
    Vector logarithmSumError{};
    evaluateTwoSumBitExact(integerExponentFloat, leadingProduct, logarithmSumHigh, logarithmSumError);
    const Vector logarithmCombinedLow = highway::Add(logarithmSumError, trailingProduct);
    logarithmEstimateOut = highway::Add(logarithmSumHigh, logarithmCombinedLow);
    logarithmHighOut = maskTwelveBits(logarithmEstimateOut);
    logarithmLowOut = highway::Add(highway::Sub(logarithmSumHigh, logarithmHighOut), logarithmCombinedLow);
}

// Reconstructs positive float32 power from Dekker-split log2(base) (supports normal fast path and full fallback).
template <bool useNormalScaleOnly, class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluatePositivePowerFloatVector(Tag tag, Vector positiveBase, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::Rebind<std::int32_t, Tag> signedTag;
    const highway::Rebind<std::uint32_t, Tag> unsignedTag;
    const auto splitMask = highway::Set(unsignedTag, constants::dekkerSplitMaskFloat);

    Vector integerExponentFloat{};
    Vector mantissa{};
    if constexpr (useNormalScaleOnly) {
        reduceNormalPositiveLogarithmWithOffsetBitExact<constants::logarithmSquareRootHalfOffsetFloat>(
            tag, positiveBase, integerExponentFloat, mantissa);
    } else {
        reducePositiveLogarithmWithOffsetBitExact<constants::logarithmSquareRootHalfOffsetFloat>(
            tag, positiveBase, integerExponentFloat, mantissa);
    }

    Vector logarithmHigh{};
    Vector logarithmLow{};
    Vector logarithmEstimate{};
    evaluateSplitBaseTwoLogarithmFloatVector(tag, integerExponentFloat, mantissa, logarithmHigh, logarithmLow,
                                             logarithmEstimate);

    const Vector coarseProduct = highway::Mul(exponent, logarithmEstimate);
    const Vector underflowGuard = highway::Set(tag, constants::powerCoarseUnderflowBoundFloat);
    const Vector overflowGuard = highway::Set(tag, constants::powerCoarseOverflowBoundFloat);
    Vector safeExponent = exponent;
    Vector safeLogarithmHigh = logarithmHigh;
    Vector safeLogarithmLow = logarithmLow;
    if constexpr (!useNormalScaleOnly) {
        const auto isProductInRange =
            highway::And(highway::IsFinite(coarseProduct), highway::And(highway::Gt(coarseProduct, underflowGuard),
                                                                        highway::Lt(coarseProduct, overflowGuard)));
        safeExponent = highway::IfThenElseZero(isProductInRange, exponent);
        safeLogarithmHigh = highway::IfThenElseZero(isProductInRange, logarithmHigh);
        safeLogarithmLow = highway::IfThenElseZero(isProductInRange, logarithmLow);
    }

    const Vector exponentHigh =
        highway::BitCast(tag, highway::And(highway::BitCast(unsignedTag, safeExponent), splitMask));
    const Vector exponentLow = highway::Sub(safeExponent, exponentHigh);
    const Vector productHigh = highway::Mul(exponentHigh, safeLogarithmHigh);
    const Vector productLow = highway::Add(
        highway::Add(highway::Mul(exponentHigh, safeLogarithmLow), highway::Mul(exponentLow, safeLogarithmHigh)),
        highway::Mul(exponentLow, safeLogarithmLow));
    const Vector productTotal = highway::Add(productHigh, productLow);

    const Vector underflowBound = highway::Set(tag, constants::baseTwoExponentialUnderflowBoundFloat);
    const Vector overflowBound = highway::Set(tag, constants::baseTwoExponentialOverflowBoundFloat);
    const Vector clampedProduct =
        useNormalScaleOnly ? productTotal : clampBitExact(productTotal, underflowBound, overflowBound);
    const Vector roundingShifter = highway::Set(tag, constants::roundingShifterFloat);
    const Vector shifted = highway::Add(clampedProduct, roundingShifter);
    const Vector integerPartFloat = highway::Sub(shifted, roundingShifter);
    const auto integerPartSigned =
        highway::Sub(highway::BitCast(signedTag, shifted), highway::BitCast(signedTag, roundingShifter));
    const Vector fractionalPart = highway::Add(highway::Sub(productHigh, integerPartFloat), productLow);
    const Vector polynomial = evaluateBaseTwoExponentialPolynomialBitExact(tag, fractionalPart);

    if constexpr (useNormalScaleOnly) {
        return reconstructNormalPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
    }
    Vector result = reconstructPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
    result = highway::IfThenElseZero(
        highway::And(highway::Gt(coarseProduct, underflowGuard), highway::Gt(productTotal, underflowBound)), result);
    return highway::IfThenElse(
        highway::Or(highway::Ge(coarseProduct, overflowGuard), highway::Ge(productTotal, overflowBound)),
        highway::Inf(tag), result);
}

// Reconstructs positive double power (< 3e-8 max relative error; zero divisions).
template <bool useNormalScaleOnly, class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluatePositivePowerDoubleVector(Tag tag, Vector positiveBase, Vector exponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::Rebind<std::int64_t, Tag> signedTag;

    const Vector inverseNaturalLogarithmOfTwo = highway::Set(tag, constants::inverseNaturalLogarithmOfTwoDouble);
    Vector integerExponentFloat{};
    Vector mantissa{};
    if constexpr (useNormalScaleOnly) {
        reduceNormalPositiveLogarithmWithOffsetBitExact<constants::logarithmTwoThirdsOffsetDouble>(
            tag, positiveBase, integerExponentFloat, mantissa);
    } else {
        reducePositiveLogarithmWithOffsetBitExact<constants::logarithmTwoThirdsOffsetDouble>(
            tag, positiveBase, integerExponentFloat, mantissa);
    }
    const Vector mantissaNaturalLogarithm = evaluateMantissaNaturalLogarithmZeroDivisionBitExact(tag, mantissa);
    const Vector baseTwoLogarithm =
        multiplyAddBitExact(mantissaNaturalLogarithm, inverseNaturalLogarithmOfTwo, integerExponentFloat);

    const Vector product = highway::Mul(exponent, baseTwoLogarithm);
    const Vector underflowBound = highway::Set(tag, constants::baseTwoExponentialUnderflowBoundDouble);
    const Vector overflowBound = highway::Set(tag, constants::baseTwoExponentialOverflowBoundDouble);
    const Vector clampedProduct =
        useNormalScaleOnly ? product
                           : clampBitExact(highway::IfThenElse(highway::IsFinite(product), product, highway::Zero(tag)),
                                           underflowBound, overflowBound);

    const Vector roundingShifter = highway::Set(tag, constants::roundingShifterDouble);
    const Vector shifted = highway::Add(clampedProduct, roundingShifter);
    const Vector integerPartFloat = highway::Sub(shifted, roundingShifter);
    const auto integerPartSigned =
        highway::Sub(highway::BitCast(signedTag, shifted), highway::BitCast(signedTag, roundingShifter));
    const Vector fractionalPart = highway::Sub(clampedProduct, integerPartFloat);
    const Vector polynomial = evaluateBaseTwoExponentialPolynomialBitExact(tag, fractionalPart);

    if constexpr (useNormalScaleOnly) {
        return reconstructNormalPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
    }
    Vector result = reconstructPowerOfTwoScaleBitExact(tag, polynomial, integerPartSigned);
    result = highway::IfThenElseZero(highway::Gt(product, underflowBound), result);
    return highway::IfThenElse(highway::Ge(product, overflowBound), highway::Inf(tag), result);
}

} // namespace derivean::engine::fastMathematics::detail
