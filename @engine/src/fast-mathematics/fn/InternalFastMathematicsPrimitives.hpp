// Shared pure IEEE-754 Google Highway primitives enforcing zero FMA contraction and exact
// lane-count-independent bitwise parity across macOS arm64 NEON and Windows x64 SSE/AVX2.
#pragma once

#include "fast-mathematics/constant/FastExponentialConstants.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::fastMathematics::detail {

// Pure IEEE-754 separate multiply and add (never fused multiply-add) so ARM64 NEON and x64 SSE/AVX2
// produce identical double-rounded bit patterns.
template <class Vector>
[[nodiscard]] inline Vector multiplyAddBitExact(Vector factorOne, Vector factorTwo, Vector addend) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    return highway::Add(highway::Mul(factorOne, factorTwo), addend);
}

// Pure IEEE-754 separate multiply and subtract (minuend - factorOne * factorTwo) without FMA contraction.
template <class Vector>
[[nodiscard]] inline Vector negateMultiplyAddBitExact(Vector factorOne, Vector factorTwo, Vector minuend) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    return highway::Sub(minuend, highway::Mul(factorOne, factorTwo));
}

// Deterministic IEEE-754 clamp via comparison masks (avoids x86 minps vs ARM64 fminnm NaN/signed-zero divergence).
template <class Vector>
[[nodiscard]] inline Vector clampBitExact(Vector value, Vector minimumValue, Vector maximumValue) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const Vector clampedLow = highway::IfThenElse(highway::Lt(value, minimumValue), minimumValue, value);
    return highway::IfThenElse(highway::Gt(clampedLow, maximumValue), maximumValue, clampedLow);
}

// Exact Knuth TwoSum error-free transformation (sumOut + errorOut == first + second exactly, zero FMA).
template <class Vector>
inline void evaluateTwoSumBitExact(Vector first, Vector second, Vector& sumOut, Vector& errorOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const Vector sum = highway::Add(first, second);
    const Vector recoveredSecond = highway::Sub(sum, first);
    const Vector firstError = highway::Sub(first, highway::Sub(sum, recoveredSecond));
    const Vector secondError = highway::Sub(second, recoveredSecond);
    sumOut = sum;
    errorOut = highway::Add(firstError, secondError);
}

// Converts a small signed integer vector (|k| <= 2^21 float, |k| <= 2^50 double) to exact floating point
// via IEEE-754 shifter bias addition (2 instructions, identical on ARM64 NEON and x64 SSE2/AVX2).
template <class Tag, class SignedVector>
[[nodiscard]] inline hwy::HWY_NAMESPACE::VFromD<Tag> convertSmallSignedIntegerToFloatingPointBitExact(
    Tag tag, SignedVector integerValue) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    const highway::Rebind<SignedLane, Tag> signedTag;
    constexpr LaneType shifterScalar =
        std::is_same_v<LaneType, float> ? constants::roundingShifterFloat : constants::roundingShifterDouble;
    const auto shifterVector = highway::Set(tag, shifterScalar);
    const auto shifterBits = highway::BitCast(signedTag, shifterVector);
    return highway::Sub(highway::BitCast(tag, highway::Add(shifterBits, integerValue)), shifterVector);
}

// Builds 2^integerExponent via IEEE-754 exponent bias addition and bit shift (valid for |k| <= 126 float / 1022
// double).
template <class Tag, class SignedVector>
[[nodiscard]] inline hwy::HWY_NAMESPACE::VFromD<Tag> buildPowerOfTwoScaleFactorBitExact(
    Tag tag, SignedVector integerExponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    using SignedLane = hwy::MakeSigned<LaneType>;
    const highway::Rebind<SignedLane, Tag> signedTag;
    constexpr SignedLane exponentBiasScalar =
        std::is_same_v<LaneType, float> ? constants::ieeeExponentBiasFloat : constants::ieeeExponentBiasDouble;
    constexpr int mantissaBitWidth =
        std::is_same_v<LaneType, float> ? constants::ieeeMantissaBitsFloat : constants::ieeeMantissaBitsDouble;
    return highway::BitCast(tag, highway::ShiftLeft<mantissaBitWidth>(
                                     highway::Add(integerExponent, highway::Set(signedTag, exponentBiasScalar))));
}

// Single-shift 2^k scaling for normal exponents (|k| <= 125 float / 1021 double), bit-for-bit identical
// to split scaling on all normal outputs because power-of-2 multiplication shifts only the exponent field.
template <class Tag, class Vector, class SignedVector>
[[nodiscard]] inline Vector reconstructNormalPowerOfTwoScaleBitExact(Tag tag, Vector polynomial,
                                                                     SignedVector integerExponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    return hwy::HWY_NAMESPACE::Mul(polynomial, buildPowerOfTwoScaleFactorBitExact(tag, integerExponent));
}

// Split half-exponent 2^k = 2^k1 * 2^k2 scaling for full normal + subnormal reconstruction without bias overflow.
template <class Tag, class Vector, class SignedVector>
[[nodiscard]] inline Vector reconstructPowerOfTwoScaleBitExact(Tag tag, Vector polynomial,
                                                               SignedVector integerExponent) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const auto firstHalfExponent = highway::ShiftRight<1>(integerExponent);
    const auto secondHalfExponent = highway::Sub(integerExponent, firstHalfExponent);
    const auto firstScale = buildPowerOfTwoScaleFactorBitExact(tag, firstHalfExponent);
    const auto secondScale = buildPowerOfTwoScaleFactorBitExact(tag, secondHalfExponent);
    return highway::Mul(highway::Mul(polynomial, firstScale), secondScale);
}

// Evaluates a unary SIMD kernel with 2x unrolling and a single combined AllTrue fast-path check per
// pair of vectors (halving SIMD-to-GPR transfer overhead while saturating parallel execution pipes).
template <class LaneType, class FastMaskEvaluator, class FastKernelEvaluator, class FallbackEvaluator>
inline void evaluateUnaryBatchFastPathBitExact(const LaneType* inputs, LaneType* outputs, std::size_t count,
                                               FastMaskEvaluator&& isFastVector, FastKernelEvaluator&& evaluateFast,
                                               FallbackEvaluator&& evaluateFallback) noexcept {
#pragma STDC FP_CONTRACT OFF
    if (count == 0U || inputs == nullptr || outputs == nullptr) {
        return;
    }
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<LaneType> vectorTag;
    const std::size_t laneCount = highway::Lanes(vectorTag);
    const std::size_t doubleLaneStride = laneCount * 2U;
    std::size_t elementIndex = 0U;
    for (; elementIndex + doubleLaneStride <= count; elementIndex += doubleLaneStride) {
        const auto firstInput = highway::LoadU(vectorTag, inputs + elementIndex);
        const auto secondInput = highway::LoadU(vectorTag, inputs + elementIndex + laneCount);
        if (highway::AllTrue(vectorTag, highway::And(isFastVector(vectorTag, firstInput),
                                                     isFastVector(vectorTag, secondInput)))) [[likely]] {
            highway::StoreU(evaluateFast(vectorTag, firstInput), vectorTag, outputs + elementIndex);
            highway::StoreU(evaluateFast(vectorTag, secondInput), vectorTag, outputs + elementIndex + laneCount);
        } else {
            highway::StoreU(evaluateFallback(vectorTag, firstInput), vectorTag, outputs + elementIndex);
            highway::StoreU(evaluateFallback(vectorTag, secondInput), vectorTag, outputs + elementIndex + laneCount);
        }
    }
    for (; elementIndex + laneCount <= count; elementIndex += laneCount) {
        const auto inputVector = highway::LoadU(vectorTag, inputs + elementIndex);
        if (highway::AllTrue(vectorTag, isFastVector(vectorTag, inputVector))) [[likely]] {
            highway::StoreU(evaluateFast(vectorTag, inputVector), vectorTag, outputs + elementIndex);
        } else {
            highway::StoreU(evaluateFallback(vectorTag, inputVector), vectorTag, outputs + elementIndex);
        }
    }
    if (elementIndex < count) {
        const highway::FixedTag<LaneType, 1U> scalarTag;
        for (; elementIndex < count; ++elementIndex) {
            const auto scalarInput = highway::Set(scalarTag, inputs[elementIndex]);
            const auto scalarResult = highway::AllTrue(scalarTag, isFastVector(scalarTag, scalarInput))
                                          ? evaluateFast(scalarTag, scalarInput)
                                          : evaluateFallback(scalarTag, scalarInput);
            outputs[elementIndex] = highway::GetLane(scalarResult);
        }
    }
}

// Evaluates a binary SIMD kernel with 2x unrolling and a single combined AllTrue fast-path check per pair.
template <class LaneType, class FastMaskEvaluator, class FastKernelEvaluator, class FallbackEvaluator>
inline void evaluateBinaryBatchFastPathBitExact(const LaneType* firstInputs, const LaneType* secondInputs,
                                                LaneType* outputs, std::size_t count, FastMaskEvaluator&& isFastVector,
                                                FastKernelEvaluator&& evaluateFast,
                                                FallbackEvaluator&& evaluateFallback) noexcept {
#pragma STDC FP_CONTRACT OFF
    if (count == 0U || firstInputs == nullptr || secondInputs == nullptr || outputs == nullptr) {
        return;
    }
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<LaneType> vectorTag;
    const std::size_t laneCount = highway::Lanes(vectorTag);
    const std::size_t doubleLaneStride = laneCount * 2U;
    std::size_t elementIndex = 0U;
    for (; elementIndex + doubleLaneStride <= count; elementIndex += doubleLaneStride) {
        const auto firstZero = highway::LoadU(vectorTag, firstInputs + elementIndex);
        const auto secondZero = highway::LoadU(vectorTag, secondInputs + elementIndex);
        const auto firstOne = highway::LoadU(vectorTag, firstInputs + elementIndex + laneCount);
        const auto secondOne = highway::LoadU(vectorTag, secondInputs + elementIndex + laneCount);
        if (highway::AllTrue(vectorTag, highway::And(isFastVector(vectorTag, firstZero, secondZero),
                                                     isFastVector(vectorTag, firstOne, secondOne)))) [[likely]] {
            highway::StoreU(evaluateFast(vectorTag, firstZero, secondZero), vectorTag, outputs + elementIndex);
            highway::StoreU(evaluateFast(vectorTag, firstOne, secondOne), vectorTag,
                            outputs + elementIndex + laneCount);
        } else {
            highway::StoreU(evaluateFallback(vectorTag, firstZero, secondZero), vectorTag, outputs + elementIndex);
            highway::StoreU(evaluateFallback(vectorTag, firstOne, secondOne), vectorTag,
                            outputs + elementIndex + laneCount);
        }
    }
    for (; elementIndex + laneCount <= count; elementIndex += laneCount) {
        const auto firstVector = highway::LoadU(vectorTag, firstInputs + elementIndex);
        const auto secondVector = highway::LoadU(vectorTag, secondInputs + elementIndex);
        if (highway::AllTrue(vectorTag, isFastVector(vectorTag, firstVector, secondVector))) [[likely]] {
            highway::StoreU(evaluateFast(vectorTag, firstVector, secondVector), vectorTag, outputs + elementIndex);
        } else {
            highway::StoreU(evaluateFallback(vectorTag, firstVector, secondVector), vectorTag, outputs + elementIndex);
        }
    }
    if (elementIndex < count) {
        const highway::FixedTag<LaneType, 1U> scalarTag;
        for (; elementIndex < count; ++elementIndex) {
            const auto firstScalar = highway::Set(scalarTag, firstInputs[elementIndex]);
            const auto secondScalar = highway::Set(scalarTag, secondInputs[elementIndex]);
            const auto scalarResult = highway::AllTrue(scalarTag, isFastVector(scalarTag, firstScalar, secondScalar))
                                          ? evaluateFast(scalarTag, firstScalar, secondScalar)
                                          : evaluateFallback(scalarTag, firstScalar, secondScalar);
            outputs[elementIndex] = highway::GetLane(scalarResult);
        }
    }
}

} // namespace derivean::engine::fastMathematics::detail
