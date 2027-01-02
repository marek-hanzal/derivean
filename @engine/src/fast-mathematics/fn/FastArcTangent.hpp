// Bit-exact Google Highway SIMD fast two-argument arc tangent atan2(coordinateY, coordinateX)
// across float and double. Uses single-division octant + tan(pi/8) range reduction with degree-9 Remez
// minimax odd polynomial and zero FMA contraction across macOS arm64 and Windows x64.
// Maximum absolute error: < 1.5e-7 (float), < 5.0e-9 (double), exact IEEE-754 quadrant signs.
#pragma once

#include "fast-mathematics/constant/FastTrigonometryConstants.hpp"
#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <type_traits>

namespace derivean::engine::fastMathematics {

namespace detail {

// Shared degree-9 odd minimax polynomial and octant/quadrant reconstruction for atan2.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>, class Mask = hwy::HWY_NAMESPACE::MFromD<Tag>>
[[nodiscard]] inline Vector finalizeArcTangentOctantVector(Tag tag, Vector reduced, Mask abovePiEighth,
                                                           Mask magnitudeYExceedsMagnitudeX, Vector coordinateY,
                                                           Vector coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;

    const Vector pi = highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::piFloat)
                                                          : static_cast<LaneType>(constants::piDouble));
    const Vector piHalf = highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::piHalfFloat)
                                                              : static_cast<LaneType>(constants::piHalfDouble));
    const Vector piFourth = highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::piFourthFloat)
                                                                : static_cast<LaneType>(constants::piFourthDouble));

    const Vector squared = highway::Mul(reduced, reduced);
    const Vector fourth = highway::Mul(squared, squared);
    const Vector cubed = highway::Mul(reduced, squared);
    const Vector pairZero =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::arcTangentCoefficientTwo)), squared,
                            highway::Set(tag, static_cast<LaneType>(constants::arcTangentCoefficientOne)));
    const Vector pairOne =
        multiplyAddBitExact(highway::Set(tag, static_cast<LaneType>(constants::arcTangentCoefficientFour)), squared,
                            highway::Set(tag, static_cast<LaneType>(constants::arcTangentCoefficientThree)));
    const Vector polynomial = multiplyAddBitExact(pairOne, fourth, pairZero);

    const Vector polynomialAngle = multiplyAddBitExact(cubed, polynomial, reduced);
    const Vector octantAngle = highway::Add(polynomialAngle, highway::IfThenElseZero(abovePiEighth, piFourth));
    const Vector firstQuadrantAngle =
        highway::IfThenElse(magnitudeYExceedsMagnitudeX, highway::Sub(piHalf, octantAngle), octantAngle);

    const auto coordinateXSignIsNegative =
        highway::RebindMask(tag, highway::Lt(highway::BitCast(signedTag, coordinateX), highway::Zero(signedTag)));
    const Vector unsignedAngle =
        highway::IfThenElse(coordinateXSignIsNegative, highway::Sub(pi, firstQuadrantAngle), firstQuadrantAngle);
    return highway::Xor(unsignedAngle, highway::And(coordinateY, highway::SignBit(tag)));
}

// Cold-path fallback handling huge inputs (> MAX/2), infinities, and NaNs.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] HWY_NOINLINE Vector evaluateFastTwoArgumentArcTangentFallbackVector(Tag tag, Vector coordinateY,
                                                                                  Vector coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector zero = highway::Zero(tag);
    const Vector half = highway::Set(tag, static_cast<LaneType>(0.5));
    const Vector tangentPiEighth =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::tangentPiEighthFloat)
                                            : static_cast<LaneType>(constants::tangentPiEighthDouble));
    const Vector halfMaximumFinite =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::halfMaximumFiniteFloat)
                                            : static_cast<LaneType>(constants::halfMaximumFiniteDouble));

    const Vector absoluteCoordinateX = highway::Abs(coordinateX);
    const Vector absoluteCoordinateY = highway::Abs(coordinateY);
    const auto magnitudeYExceedsMagnitudeX = highway::Gt(absoluteCoordinateY, absoluteCoordinateX);
    Vector smaller = highway::IfThenElse(magnitudeYExceedsMagnitudeX, absoluteCoordinateX, absoluteCoordinateY);
    Vector larger = highway::IfThenElse(magnitudeYExceedsMagnitudeX, absoluteCoordinateY, absoluteCoordinateX);

    const auto needsHalving = highway::And(highway::IsFinite(larger), highway::Gt(larger, halfMaximumFinite));
    smaller = highway::IfThenElse(needsHalving, highway::Mul(smaller, half), smaller);
    larger = highway::IfThenElse(needsHalving, highway::Mul(larger, half), larger);

    const auto bothInfinite = highway::IsInf(smaller);
    const auto onlyLargerInfinite = highway::And(highway::IsInf(larger), highway::Not(bothInfinite));
    const auto abovePiEighth = highway::Or(
        bothInfinite, highway::AndNot(onlyLargerInfinite, highway::Gt(smaller, highway::Mul(tangentPiEighth, larger))));

    const Vector numerator = highway::IfThenElse(abovePiEighth, highway::Sub(smaller, larger), smaller);
    const Vector denominator = highway::IfThenElse(abovePiEighth, highway::Add(smaller, larger), larger);
    const auto isValidRatio = highway::And(highway::Ne(denominator, zero),
                                           highway::And(highway::Not(bothInfinite), highway::Not(onlyLargerInfinite)));
    const Vector reduced = highway::IfThenElseZero(isValidRatio, highway::Div(numerator, denominator));

    const Vector signedAngle = finalizeArcTangentOctantVector(tag, reduced, abovePiEighth, magnitudeYExceedsMagnitudeX,
                                                              coordinateY, coordinateX);
    const auto isEitherNotANumber = highway::Or(highway::IsNaN(coordinateY), highway::IsNaN(coordinateX));
    return highway::IfThenElse(isEitherNotANumber, highway::NaN(tag), signedAngle);
}

// Fast-path atan2 mask: true iff both |coordinateX| and |coordinateY| are finite below MAX / 2.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline auto isFastTwoArgumentArcTangentMask(Tag tag, Vector coordinateY, Vector coordinateX) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const Vector halfMaximumFinite =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::halfMaximumFiniteFloat)
                                            : static_cast<LaneType>(constants::halfMaximumFiniteDouble));
    return highway::And(highway::Lt(highway::Abs(coordinateX), halfMaximumFinite),
                        highway::Lt(highway::Abs(coordinateY), halfMaximumFinite));
}

// Branchless fast-path atan2 for finite inputs below MAX / 2.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastTwoArgumentArcTangentCoreVector(Tag tag, Vector coordinateY,
                                                                        Vector coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector zero = highway::Zero(tag);
    const Vector tangentPiEighth =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::tangentPiEighthFloat)
                                            : static_cast<LaneType>(constants::tangentPiEighthDouble));

    const Vector absoluteCoordinateX = highway::Abs(coordinateX);
    const Vector absoluteCoordinateY = highway::Abs(coordinateY);
    const auto magnitudeYExceedsMagnitudeX = highway::Gt(absoluteCoordinateY, absoluteCoordinateX);
    const Vector smaller = highway::IfThenElse(magnitudeYExceedsMagnitudeX, absoluteCoordinateX, absoluteCoordinateY);
    const Vector larger = highway::IfThenElse(magnitudeYExceedsMagnitudeX, absoluteCoordinateY, absoluteCoordinateX);
    const auto abovePiEighth = highway::Gt(smaller, highway::Mul(tangentPiEighth, larger));

    const Vector numerator = highway::IfThenElse(abovePiEighth, highway::Sub(smaller, larger), smaller);
    const Vector denominator = highway::IfThenElse(abovePiEighth, highway::Add(smaller, larger), larger);
    const Vector reduced =
        highway::IfThenElseZero(highway::Ne(denominator, zero), highway::Div(numerator, denominator));

    return finalizeArcTangentOctantVector(tag, reduced, abovePiEighth, magnitudeYExceedsMagnitudeX, coordinateY,
                                          coordinateX);
}

} // namespace detail

// Vector kernel for atan2(coordinateY, coordinateX) over any Highway floating-point tag (float or double).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
[[nodiscard]] inline Vector evaluateFastTwoArgumentArcTangentVector(Tag tag, Vector coordinateY,
                                                                    Vector coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    if (!highway::AllTrue(tag, detail::isFastTwoArgumentArcTangentMask(tag, coordinateY, coordinateX))) [[unlikely]] {
        return detail::evaluateFastTwoArgumentArcTangentFallbackVector(tag, coordinateY, coordinateX);
    }
    return detail::evaluateFastTwoArgumentArcTangentCoreVector(tag, coordinateY, coordinateX);
}

[[nodiscard]] inline float evaluateFastTwoArgumentArcTangent(float coordinateY, float coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 1U> scalarTag;
    return highway::GetLane(evaluateFastTwoArgumentArcTangentVector(scalarTag, highway::Set(scalarTag, coordinateY),
                                                                    highway::Set(scalarTag, coordinateX)));
}

[[nodiscard]] inline double evaluateFastTwoArgumentArcTangent(double coordinateY, double coordinateX) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    return highway::GetLane(evaluateFastTwoArgumentArcTangentVector(scalarTag, highway::Set(scalarTag, coordinateY),
                                                                    highway::Set(scalarTag, coordinateX)));
}

void evaluateFastTwoArgumentArcTangentBatch(const float* coordinatesY, const float* coordinatesX, float* outputs,
                                            std::size_t count) noexcept;
void evaluateFastTwoArgumentArcTangentBatch(const double* coordinatesY, const double* coordinatesX, double* outputs,
                                            std::size_t count) noexcept;

} // namespace derivean::engine::fastMathematics
