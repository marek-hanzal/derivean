#pragma once

#include <hwy/highway.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Fast deterministic Google Highway 1.4.0 SIMD Sin/SinCos (Cody & Waite 1980; Google Highway; docs/credits.md):
// 1. Exact double-precision Cody-Waite reduction to [-pi/4, pi/4] preserves sub-millimeter phase at planetary 6,371 km
//    coordinates (|angle| up to 1.6e6 rad).
// 2. 4-wide single-precision Highway SIMD (FixedTag<float, 4U> = 1 NEON/SSE register) evaluates degree-7/6 minimax
//    sin/cos in ~6 cycles for all 4 lanes (< 1.5e-7 max error) with 100% bitwise parity across 1T/4T and Band A/B.
namespace highwayMathDetail {

inline void reduceQuadAnglesDoubleToQuadrantFloat(const double* anglesRadians, float* reducedOut,
                                                  std::int32_t* quadrantsOut) noexcept {
    constexpr double inversePiHalf = 0.6366197723675813430755350534900574;
    constexpr double piHalfHigh = 1.57079632673412561417;
    constexpr double piHalfLow = 6.07710050650619224932e-11;
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2U> pairTag;
    const auto inversePiHalfVector = highway::Set(pairTag, inversePiHalf);
    const auto piHalfHighVector = highway::Set(pairTag, piHalfHigh);
    const auto piHalfLowVector = highway::Set(pairTag, piHalfLow);

    alignas(16) std::array<double, 2U> quadrantDoubles{};
    alignas(16) std::array<double, 2U> reducedDoubles{};
    for (std::size_t half = 0U; half < 2U; ++half) {
        const auto angleVector = highway::LoadU(pairTag, anglesRadians + half * 2U);
        const auto quadrantVector = highway::Round(highway::Mul(angleVector, inversePiHalfVector));
        const auto reducedVector = highway::NegMulAdd(
            quadrantVector, piHalfLowVector, highway::NegMulAdd(quadrantVector, piHalfHighVector, angleVector));
        highway::Store(quadrantVector, pairTag, quadrantDoubles.data());
        highway::Store(reducedVector, pairTag, reducedDoubles.data());
        quadrantsOut[half * 2U + 0U] = static_cast<std::int32_t>(static_cast<std::int64_t>(quadrantDoubles[0U]) & 3LL);
        quadrantsOut[half * 2U + 1U] = static_cast<std::int32_t>(static_cast<std::int64_t>(quadrantDoubles[1U]) & 3LL);
        reducedOut[half * 2U + 0U] = static_cast<float>(reducedDoubles[0U]);
        reducedOut[half * 2U + 1U] = static_cast<float>(reducedDoubles[1U]);
    }
}

inline void evaluateFloatQuadSinCosHighway(const float* reducedFloat, const std::int32_t* quadrants, float* sinesOut,
                                           float* cosinesOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4U> floatTag;
    const highway::FixedTag<std::int32_t, 4U> signedIntegerTag;
    const highway::FixedTag<std::uint32_t, 4U> unsignedIntegerTag;

    const auto reducedAngle = highway::Load(floatTag, reducedFloat);
    const auto reducedSquared = highway::Mul(reducedAngle, reducedAngle);
    const auto reducedFourthPower = highway::Mul(reducedSquared, reducedSquared);

    // Degree-7 minimax sin(reducedAngle) on [-pi/4, pi/4] (max error < 1.2e-7).
    const auto sineCoefficientOne = highway::Set(floatTag, -1.6666665673e-1f);
    const auto sineCoefficientTwo = highway::Set(floatTag, 8.3333021030e-3f);
    const auto sineCoefficientThree = highway::Set(floatTag, -1.9807418727e-4f);
    const auto sinePolynomial =
        highway::MulAdd(reducedFourthPower, sineCoefficientThree,
                        highway::MulAdd(reducedSquared, sineCoefficientTwo, sineCoefficientOne));
    const auto sineReduced = highway::MulAdd(highway::Mul(reducedAngle, reducedSquared), sinePolynomial, reducedAngle);

    // Degree-6 minimax cos(reducedAngle) on [-pi/4, pi/4] (max error < 1.5e-7).
    const auto cosineCoefficientZero = highway::Set(floatTag, 1.0f);
    const auto cosineCoefficientOne = highway::Set(floatTag, -0.5f);
    const auto cosineCoefficientTwo = highway::Set(floatTag, 4.1666645683e-2f);
    const auto cosineCoefficientThree = highway::Set(floatTag, -1.3887316255e-3f);
    const auto cosineCoefficientFour = highway::Set(floatTag, 2.4433157118e-5f);
    const auto cosineReduced =
        highway::MulAdd(reducedFourthPower,
                        highway::MulAdd(reducedFourthPower, cosineCoefficientFour,
                                        highway::MulAdd(reducedSquared, cosineCoefficientThree, cosineCoefficientTwo)),
                        highway::MulAdd(reducedSquared, cosineCoefficientOne, cosineCoefficientZero));

    const auto quadrantVector = highway::Load(signedIntegerTag, quadrants);
    const auto oneInteger = highway::Set(signedIntegerTag, 1);
    const auto twoInteger = highway::Set(signedIntegerTag, 2);
    const auto zeroInteger = highway::Zero(signedIntegerTag);
    const auto swapMask =
        highway::RebindMask(floatTag, highway::Ne(highway::And(quadrantVector, oneInteger), zeroInteger));

    const auto rawSine = highway::IfThenElse(swapMask, cosineReduced, sineReduced);
    const auto sineSignBits =
        highway::ShiftLeft<30>(highway::BitCast(unsignedIntegerTag, highway::And(quadrantVector, twoInteger)));
    highway::Store(highway::Xor(rawSine, highway::BitCast(floatTag, sineSignBits)), floatTag, sinesOut);

    if (cosinesOut != nullptr) {
        const auto rawCosine = highway::IfThenElse(swapMask, sineReduced, cosineReduced);
        const auto cosineSignBits = highway::ShiftLeft<30>(
            highway::BitCast(unsignedIntegerTag, highway::And(highway::Add(quadrantVector, oneInteger), twoInteger)));
        highway::Store(highway::Xor(rawCosine, highway::BitCast(floatTag, cosineSignBits)), floatTag, cosinesOut);
    }
}

} // namespace highwayMathDetail

inline void evaluateQuadSineHighway(const double* inputAnglesRadians, double* outputSines) noexcept {
    alignas(16) std::array<float, 4U> reduced{};
    alignas(16) std::array<std::int32_t, 4U> quadrants{};
    alignas(16) std::array<float, 4U> sinesFloat{};
    highwayMathDetail::reduceQuadAnglesDoubleToQuadrantFloat(inputAnglesRadians, reduced.data(), quadrants.data());
    highwayMathDetail::evaluateFloatQuadSinCosHighway(reduced.data(), quadrants.data(), sinesFloat.data(), nullptr);
    outputSines[0U] = static_cast<double>(sinesFloat[0U]);
    outputSines[1U] = static_cast<double>(sinesFloat[1U]);
    outputSines[2U] = static_cast<double>(sinesFloat[2U]);
    outputSines[3U] = static_cast<double>(sinesFloat[3U]);
}

inline void evaluateQuadSinCosHighway(const double* inputAnglesRadians, double* outputSines,
                                      double* outputCosines) noexcept {
    alignas(16) std::array<float, 4U> reduced{};
    alignas(16) std::array<std::int32_t, 4U> quadrants{};
    alignas(16) std::array<float, 4U> sinesFloat{};
    alignas(16) std::array<float, 4U> cosinesFloat{};
    highwayMathDetail::reduceQuadAnglesDoubleToQuadrantFloat(inputAnglesRadians, reduced.data(), quadrants.data());
    highwayMathDetail::evaluateFloatQuadSinCosHighway(reduced.data(), quadrants.data(), sinesFloat.data(),
                                                      cosinesFloat.data());
    for (std::size_t lane = 0U; lane < 4U; ++lane) {
        outputSines[lane] = static_cast<double>(sinesFloat[lane]);
        outputCosines[lane] = static_cast<double>(cosinesFloat[lane]);
    }
}

[[nodiscard]] inline double evaluateSingleSineHighway(double angleRadians) noexcept {
    alignas(32) const std::array<double, 4U> inputs{angleRadians, 0.0, 0.0, 0.0};
    alignas(32) std::array<double, 4U> outputs{};
    evaluateQuadSineHighway(inputs.data(), outputs.data());
    return outputs[0U];
}

inline void evaluatePairSineHighway(double firstAngleRadians, double secondAngleRadians, double& firstSineOut,
                                    double& secondSineOut) noexcept {
    alignas(32) const std::array<double, 4U> inputs{firstAngleRadians, secondAngleRadians, 0.0, 0.0};
    alignas(32) std::array<double, 4U> outputs{};
    evaluateQuadSineHighway(inputs.data(), outputs.data());
    firstSineOut = outputs[0U];
    secondSineOut = outputs[1U];
}

inline void evaluatePairSinCosHighway(double firstAngleRadians, double secondAngleRadians, double& firstSineOut,
                                      double& secondSineOut, double& firstCosineOut, double& secondCosineOut) noexcept {
    alignas(32) const std::array<double, 4U> inputs{firstAngleRadians, secondAngleRadians, 0.0, 0.0};
    alignas(32) std::array<double, 4U> sines{};
    alignas(32) std::array<double, 4U> cosines{};
    evaluateQuadSinCosHighway(inputs.data(), sines.data(), cosines.data());
    firstSineOut = sines[0U];
    secondSineOut = sines[1U];
    firstCosineOut = cosines[0U];
    secondCosineOut = cosines[1U];
}

} // namespace derivean::engine::terrainArchetypes::detail
