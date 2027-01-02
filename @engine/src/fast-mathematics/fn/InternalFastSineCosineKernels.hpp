// Internal Cody-Waite range reduction, Remez minimax polynomial, and cold Payne-Hanek fallback kernels
// for bit-exact Google Highway fast sine/cosine across float (degree 7/8) and double (degree 11/12).
#pragma once

#include "fast-mathematics/constant/FastExponentialConstants.hpp"
#include "fast-mathematics/constant/FastTrigonometryConstants.hpp"
#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

#include <hwy/highway.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::fastMathematics::detail {

// Evaluates degree-7/8 (float) or degree-11/12 (double) sin/cos on [-pi/4, pi/4] and quadrant modulo 4.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>,
          class SignedVector = hwy::HWY_NAMESPACE::Vec<
              hwy::HWY_NAMESPACE::Rebind<hwy::MakeSigned<hwy::HWY_NAMESPACE::TFromD<Tag>>, Tag>>>
inline void evaluateReducedSineCosineVector(Tag tag, Vector reducedAngle, SignedVector quadrantSigned, Vector& sineOut,
                                            Vector& cosineOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    using UnsignedLane = hwy::MakeUnsigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;
    const highway::Rebind<UnsignedLane, Tag> unsignedTag;

    const Vector one = highway::Set(tag, static_cast<LaneType>(1.0));
    const Vector negativeHalf = highway::Set(tag, static_cast<LaneType>(-0.5));
    const Vector squared = highway::Mul(reducedAngle, reducedAngle);
    const Vector fourth = highway::Mul(squared, squared);
    const Vector cubed = highway::Mul(reducedAngle, squared);

    Vector sinePolynomial;
    Vector cosinePolynomial;
    if constexpr (isSinglePrecision) {
        const Vector sinePair = multiplyAddBitExact(highway::Set(tag, constants::sineCoefficientTwoFloat), squared,
                                                    highway::Set(tag, constants::sineCoefficientOneFloat));
        sinePolynomial = multiplyAddBitExact(highway::Set(tag, constants::sineCoefficientThreeFloat), fourth, sinePair);
        const Vector cosinePair = multiplyAddBitExact(highway::Set(tag, constants::cosineCoefficientThreeFloat),
                                                      squared, highway::Set(tag, constants::cosineCoefficientTwoFloat));
        cosinePolynomial =
            multiplyAddBitExact(highway::Set(tag, constants::cosineCoefficientFourFloat), fourth, cosinePair);
    } else {
        const Vector eighth = highway::Mul(fourth, fourth);
        const Vector sineLowPair = multiplyAddBitExact(highway::Set(tag, constants::sineCoefficientTwoDouble), squared,
                                                       highway::Set(tag, constants::sineCoefficientOneDouble));
        const Vector sineHighPair =
            multiplyAddBitExact(highway::Set(tag, constants::sineCoefficientFourDouble), squared,
                                highway::Set(tag, constants::sineCoefficientThreeDouble));
        sinePolynomial = multiplyAddBitExact(highway::Set(tag, constants::sineCoefficientFiveDouble), eighth,
                                             multiplyAddBitExact(sineHighPair, fourth, sineLowPair));
        const Vector cosineLowPair =
            multiplyAddBitExact(highway::Set(tag, constants::cosineCoefficientThreeDouble), squared,
                                highway::Set(tag, constants::cosineCoefficientTwoDouble));
        const Vector cosineHighPair =
            multiplyAddBitExact(highway::Set(tag, constants::cosineCoefficientFiveDouble), squared,
                                highway::Set(tag, constants::cosineCoefficientFourDouble));
        cosinePolynomial = multiplyAddBitExact(highway::Set(tag, constants::cosineCoefficientSixDouble), eighth,
                                               multiplyAddBitExact(cosineHighPair, fourth, cosineLowPair));
    }

    const Vector sineReduced = multiplyAddBitExact(cubed, sinePolynomial, reducedAngle);
    const Vector cosineReduced =
        multiplyAddBitExact(fourth, cosinePolynomial, multiplyAddBitExact(negativeHalf, squared, one));

    const auto zeroInteger = highway::Zero(signedTag);
    const auto oneInteger = highway::Set(signedTag, static_cast<SignedLane>(1));
    const auto twoInteger = highway::Set(signedTag, static_cast<SignedLane>(2));
    const auto threeInteger = highway::Set(signedTag, static_cast<SignedLane>(3));

    const auto quadrantModuloFour = highway::And(quadrantSigned, threeInteger);
    const auto swapMask =
        highway::RebindMask(tag, highway::Ne(highway::And(quadrantModuloFour, oneInteger), zeroInteger));

    const Vector rawSine = highway::IfThenElse(swapMask, cosineReduced, sineReduced);
    const Vector rawCosine = highway::IfThenElse(swapMask, sineReduced, cosineReduced);

    constexpr int signBitShift = isSinglePrecision ? 30 : 62;
    const auto sineSignMask =
        highway::ShiftLeft<signBitShift>(highway::BitCast(unsignedTag, highway::And(quadrantModuloFour, twoInteger)));
    const auto cosineSignMask = highway::ShiftLeft<signBitShift>(
        highway::BitCast(unsignedTag, highway::And(highway::Add(quadrantModuloFour, oneInteger), twoInteger)));

    sineOut = highway::Xor(rawSine, highway::BitCast(tag, sineSignMask));
    cosineOut = highway::Xor(rawCosine, highway::BitCast(tag, cosineSignMask));
}

// Cold-path exact Payne-Hanek / double Cody-Waite scalar fallback for huge finite angles
// (|angle| >= 1e5 rad float / >= 2e8 rad double); defined out-of-line in FastSineCosine.cpp.
void evaluateHugeAngleSineCosineScalarDouble(double angleRadians, double& sineOut, double& cosineOut) noexcept;

// Core Cody-Waite reduction and polynomial evaluation for in-range finite angles.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
inline void evaluateCodyWaiteSineCosineVector(Tag tag, Vector angleRadians, Vector& sineOut,
                                              Vector& cosineOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;
    const highway::Rebind<SignedLane, Tag> signedTag;

    const Vector twoOverPi = highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::twoOverPiFloat)
                                                                 : static_cast<LaneType>(constants::twoOverPiDouble));
    const Vector roundingShifter =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::roundingShifterFloat)
                                            : static_cast<LaneType>(constants::roundingShifterDouble));

    const Vector scaled = highway::Mul(angleRadians, twoOverPi);
    const Vector shifted = highway::Add(scaled, roundingShifter);
    const Vector quadrantFloat = highway::Sub(shifted, roundingShifter);
    const auto quadrantSigned =
        highway::Sub(highway::BitCast(signedTag, shifted), highway::BitCast(signedTag, roundingShifter));

    Vector reducedAngle;
    if constexpr (isSinglePrecision) {
        const Vector stepOne =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartOneFloat), angleRadians);
        const Vector stepTwo =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartTwoFloat), stepOne);
        const Vector stepThree =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartThreeFloat), stepTwo);
        reducedAngle =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartFourFloat), stepThree);
    } else {
        const Vector stepOne =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartOneDouble), angleRadians);
        const Vector stepTwo =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartTwoDouble), stepOne);
        reducedAngle =
            negateMultiplyAddBitExact(quadrantFloat, highway::Set(tag, constants::piHalfPartThreeDouble), stepTwo);
    }
    evaluateReducedSineCosineVector(tag, reducedAngle, quadrantSigned, sineOut, cosineOut);
}

// Cold-path fallback for vectors containing huge finite angles, infinities, or NaNs (noinline prevents stack spills).
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
HWY_NOINLINE void evaluateFastSineCosineFallbackVector(Tag tag, Vector angleRadians, Vector& sineOut,
                                                       Vector& cosineOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector maximumExactAngle =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::codyWaiteMaximumAngleFloat)
                                            : static_cast<LaneType>(constants::codyWaiteMaximumAngleDouble));
    const auto isFiniteMask = highway::IsFinite(angleRadians);
    const auto isInCodyWaiteRange =
        highway::And(isFiniteMask, highway::Lt(highway::Abs(angleRadians), maximumExactAngle));
    const Vector safeAngle = highway::IfThenElseZero(isInCodyWaiteRange, angleRadians);

    evaluateCodyWaiteSineCosineVector(tag, safeAngle, sineOut, cosineOut);

    const std::size_t laneCount = highway::Lanes(tag);
    alignas(64) std::array<LaneType, 16U> angleLanes{};
    alignas(64) std::array<LaneType, 16U> sineLanes{};
    alignas(64) std::array<LaneType, 16U> cosineLanes{};
    highway::StoreU(angleRadians, tag, angleLanes.data());
    highway::StoreU(sineOut, tag, sineLanes.data());
    highway::StoreU(cosineOut, tag, cosineLanes.data());
    const double maximumThreshold = isSinglePrecision ? static_cast<double>(constants::codyWaiteMaximumAngleFloat)
                                                      : constants::codyWaiteMaximumAngleDouble;
    for (std::size_t laneIndex = 0U; laneIndex < laneCount; ++laneIndex) {
        const double laneAngle = static_cast<double>(angleLanes[laneIndex]);
        if (std::isfinite(laneAngle) && std::abs(laneAngle) >= maximumThreshold) {
            double hugeSine = 0.0;
            double hugeCosine = 0.0;
            evaluateHugeAngleSineCosineScalarDouble(laneAngle, hugeSine, hugeCosine);
            sineLanes[laneIndex] = static_cast<LaneType>(hugeSine);
            cosineLanes[laneIndex] = static_cast<LaneType>(hugeCosine);
        }
    }
    sineOut = highway::LoadU(tag, sineLanes.data());
    cosineOut = highway::LoadU(tag, cosineLanes.data());

    const auto notFiniteMask = highway::Not(isFiniteMask);
    const Vector quietNotANumber = highway::NaN(tag);
    sineOut = highway::IfThenElse(notFiniteMask, quietNotANumber, sineOut);
    cosineOut = highway::IfThenElse(notFiniteMask, quietNotANumber, cosineOut);
}

} // namespace derivean::engine::fastMathematics::detail
