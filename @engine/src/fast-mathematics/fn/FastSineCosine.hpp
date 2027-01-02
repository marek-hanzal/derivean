// Bit-exact Google Highway SIMD fast sine/cosine across float and double.
// Uses Cody-Waite 4-part (float) / 3-part (double) quadrant range reduction plus an out-of-line
// portable 32-bit-limb Payne-Hanek fallback for arbitrary huge angles, paired with degree-7/8 (float)
// and degree-11/12 (double) Remez minimax polynomials and zero FMA contraction across macOS arm64 / Windows x64.
// Maximum absolute error: < 1.5e-7 (float), < 2.5e-15 (double), exact sin(0) = 0 and cos(0) = 1.
#pragma once

#include "fast-mathematics/fn/InternalFastSineCosineKernels.hpp"
#include "fast-mathematics/schema/SineCosinePairDouble.hpp"
#include "fast-mathematics/schema/SineCosinePairFloat.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <type_traits>

namespace derivean::engine::fastMathematics {

// Vector kernel for simultaneous (sin(angleRadians), cos(angleRadians)) over any Highway floating-point tag.
template <class Tag, class Vector = hwy::HWY_NAMESPACE::VFromD<Tag>>
inline void evaluateFastSineCosineVector(Tag tag, Vector angleRadians, Vector& sineOut, Vector& cosineOut) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    using LaneType = highway::TFromD<Tag>;
    constexpr bool isSinglePrecision = std::is_same_v<LaneType, float>;

    const Vector maximumExactAngle =
        highway::Set(tag, isSinglePrecision ? static_cast<LaneType>(constants::codyWaiteMaximumAngleFloat)
                                            : static_cast<LaneType>(constants::codyWaiteMaximumAngleDouble));
    if (!highway::AllTrue(tag, highway::Lt(highway::Abs(angleRadians), maximumExactAngle))) [[unlikely]] {
        detail::evaluateFastSineCosineFallbackVector(tag, angleRadians, sineOut, cosineOut);
        return;
    }
    detail::evaluateCodyWaiteSineCosineVector(tag, angleRadians, sineOut, cosineOut);
}

[[nodiscard]] inline SineCosinePairFloat evaluateFastSineCosine(float angleRadians) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 1U> scalarTag;
    auto sineVector = highway::Zero(scalarTag);
    auto cosineVector = highway::Zero(scalarTag);
    evaluateFastSineCosineVector(scalarTag, highway::Set(scalarTag, angleRadians), sineVector, cosineVector);
    return SineCosinePairFloat{.sine = highway::GetLane(sineVector), .cosine = highway::GetLane(cosineVector)};
}

[[nodiscard]] inline SineCosinePairDouble evaluateFastSineCosine(double angleRadians) noexcept {
#pragma STDC FP_CONTRACT OFF
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    auto sineVector = highway::Zero(scalarTag);
    auto cosineVector = highway::Zero(scalarTag);
    evaluateFastSineCosineVector(scalarTag, highway::Set(scalarTag, angleRadians), sineVector, cosineVector);
    return SineCosinePairDouble{.sine = highway::GetLane(sineVector), .cosine = highway::GetLane(cosineVector)};
}

[[nodiscard]] inline float evaluateFastSine(float angleRadians) noexcept {
    return evaluateFastSineCosine(angleRadians).sine;
}

[[nodiscard]] inline double evaluateFastSine(double angleRadians) noexcept {
    return evaluateFastSineCosine(angleRadians).sine;
}

[[nodiscard]] inline float evaluateFastCosine(float angleRadians) noexcept {
    return evaluateFastSineCosine(angleRadians).cosine;
}

[[nodiscard]] inline double evaluateFastCosine(double angleRadians) noexcept {
    return evaluateFastSineCosine(angleRadians).cosine;
}

void evaluateFastSineCosineBatch(const float* anglesRadians, float* sinesOut, float* cosinesOut,
                                 std::size_t count) noexcept;
void evaluateFastSineCosineBatch(const double* anglesRadians, double* sinesOut, double* cosinesOut,
                                 std::size_t count) noexcept;

} // namespace derivean::engine::fastMathematics
