#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/fn/FastSineCosine.hpp"

#include <hwy/highway.h>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::fastMathematics {
namespace {

// Portable 32-bit-limb Payne-Hanek modulo pi/2 reduction for huge finite angles (|angle| >= 2e8 rad).
// Uses strictly uint32_t/uint64_t integer arithmetic and non-contracted IEEE-754 double multiplication.
void reduceHugeAnglePayneHanekScalar(double angleRadians, std::int64_t& quadrantOut, double& reducedAngleOut) noexcept {
    const bool isNegative = angleRadians < 0.0;
    const double magnitude = std::abs(angleRadians);
    const std::uint64_t magnitudeBits = std::bit_cast<std::uint64_t>(magnitude);
    const int biasedExponent = static_cast<int>((magnitudeBits >> 52U) & 0x7FFULL);
    const int binaryExponent = biasedExponent - 1023;
    const std::uint64_t significand = (1ULL << 52U) | (magnitudeBits & ((1ULL << 52U) - 1ULL));
    const int bitShift = binaryExponent - 52;
    const int firstBit = (bitShift > 2) ? (bitShift - 2) : 0;
    const std::size_t firstWordIndex = static_cast<std::size_t>(firstBit / 32);
    const unsigned int intraWordShift = static_cast<unsigned int>(firstBit % 32);

    std::array<std::uint32_t, 5U> sourceWords{};
    for (std::size_t wordOffset = 0U; wordOffset < 5U; ++wordOffset) {
        const std::size_t tableIndex = firstWordIndex + wordOffset;
        sourceWords[wordOffset] =
            (tableIndex < constants::twoOverPiBinaryWords.size()) ? constants::twoOverPiBinaryWords[tableIndex] : 0U;
    }
    const auto extractShiftedWord = [&](std::size_t wordOffset) noexcept -> std::uint32_t {
        if (intraWordShift == 0U) {
            return sourceWords[wordOffset];
        }
        return static_cast<std::uint32_t>((sourceWords[wordOffset] << intraWordShift) |
                                          (sourceWords[wordOffset + 1U] >> (32U - intraWordShift)));
    };
    const std::array<std::uint64_t, 4U> constantLimbs{
        extractShiftedWord(3U),
        extractShiftedWord(2U),
        extractShiftedWord(1U),
        extractShiftedWord(0U),
    };

    const std::uint64_t significandLow = significand & 0xFFFFFFFFULL;
    const std::uint64_t significandHigh = significand >> 32U;
    std::array<std::uint64_t, 6U> productLimbs{};
    for (std::size_t limbIndex = 0U; limbIndex < 4U; ++limbIndex) {
        const std::uint64_t lowProduct = significandLow * constantLimbs[limbIndex];
        productLimbs[limbIndex] += lowProduct & 0xFFFFFFFFULL;
        productLimbs[limbIndex + 1U] += lowProduct >> 32U;
        const std::uint64_t highProduct = significandHigh * constantLimbs[limbIndex];
        productLimbs[limbIndex + 1U] += highProduct & 0xFFFFFFFFULL;
        productLimbs[limbIndex + 2U] += highProduct >> 32U;
    }
    for (std::size_t limbIndex = 0U; limbIndex < 5U; ++limbIndex) {
        productLimbs[limbIndex + 1U] += productLimbs[limbIndex] >> 32U;
        productLimbs[limbIndex] &= 0xFFFFFFFFULL;
    }

    const int shiftRightBits = 66 - (bitShift - firstBit);
    const std::size_t wordIndex = static_cast<std::size_t>(shiftRightBits / 32);
    const unsigned int bitOffset = static_cast<unsigned int>(shiftRightBits % 32);
    const auto readLimb = [&](std::size_t index) noexcept -> std::uint64_t {
        return (index < productLimbs.size()) ? productLimbs[index] : 0ULL;
    };
    const std::uint64_t lowWordPair = readLimb(wordIndex) | (readLimb(wordIndex + 1U) << 32U);
    const std::uint64_t quadrantAndFraction =
        (bitOffset == 0U) ? lowWordPair
                          : ((lowWordPair >> bitOffset) | (readLimb(wordIndex + 2U) << (64U - bitOffset)));

    std::uint64_t quadrantUnsigned = (quadrantAndFraction >> 62U) & 3ULL;
    constexpr std::uint64_t fullFractionScale = 1ULL << 62U;
    constexpr std::uint64_t halfFractionScale = 1ULL << 61U;
    const std::uint64_t fractionUnsigned = quadrantAndFraction & (fullFractionScale - 1ULL);
    constexpr double inverseFullFractionScale = 1.0 / 4611686018427387904.0;
    double signedFraction = 0.0;
    if (fractionUnsigned >= halfFractionScale) {
        quadrantUnsigned = (quadrantUnsigned + 1ULL) & 3ULL;
        signedFraction = -static_cast<double>(fullFractionScale - fractionUnsigned) * inverseFullFractionScale;
    } else {
        signedFraction = static_cast<double>(fractionUnsigned) * inverseFullFractionScale;
    }

    double reduced = signedFraction * constants::piHalfDouble;
    if (isNegative) {
        reduced = -reduced;
        quadrantUnsigned = (4ULL - quadrantUnsigned) & 3ULL;
    }
    quadrantOut = static_cast<std::int64_t>(quadrantUnsigned);
    reducedAngleOut = reduced;
}

template <class LaneType>
void evaluateFastSineCosineBatchTemplate(const LaneType* anglesRadians, LaneType* sinesOut, LaneType* cosinesOut,
                                         std::size_t count) noexcept {
    if (count == 0U || anglesRadians == nullptr || (sinesOut == nullptr && cosinesOut == nullptr)) {
        return;
    }
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<LaneType> vectorTag;
    const std::size_t laneCount = highway::Lanes(vectorTag);
    const std::size_t doubleLaneStride = laneCount * 2U;
    const auto maximumExactAngle = highway::Set(
        vectorTag, std::is_same_v<LaneType, float> ? static_cast<LaneType>(constants::codyWaiteMaximumAngleFloat)
                                                   : static_cast<LaneType>(constants::codyWaiteMaximumAngleDouble));
    std::size_t elementIndex = 0U;
    for (; elementIndex + doubleLaneStride <= count; elementIndex += doubleLaneStride) {
        const auto firstAngle = highway::LoadU(vectorTag, anglesRadians + elementIndex);
        const auto secondAngle = highway::LoadU(vectorTag, anglesRadians + elementIndex + laneCount);
        auto sineFirst = highway::Zero(vectorTag);
        auto cosineFirst = highway::Zero(vectorTag);
        auto sineSecond = highway::Zero(vectorTag);
        auto cosineSecond = highway::Zero(vectorTag);
        if (highway::AllTrue(vectorTag, highway::And(highway::Lt(highway::Abs(firstAngle), maximumExactAngle),
                                                     highway::Lt(highway::Abs(secondAngle), maximumExactAngle))))
            [[likely]] {
            detail::evaluateCodyWaiteSineCosineVector(vectorTag, firstAngle, sineFirst, cosineFirst);
            detail::evaluateCodyWaiteSineCosineVector(vectorTag, secondAngle, sineSecond, cosineSecond);
        } else {
            detail::evaluateFastSineCosineFallbackVector(vectorTag, firstAngle, sineFirst, cosineFirst);
            detail::evaluateFastSineCosineFallbackVector(vectorTag, secondAngle, sineSecond, cosineSecond);
        }
        if (sinesOut != nullptr) {
            highway::StoreU(sineFirst, vectorTag, sinesOut + elementIndex);
            highway::StoreU(sineSecond, vectorTag, sinesOut + elementIndex + laneCount);
        }
        if (cosinesOut != nullptr) {
            highway::StoreU(cosineFirst, vectorTag, cosinesOut + elementIndex);
            highway::StoreU(cosineSecond, vectorTag, cosinesOut + elementIndex + laneCount);
        }
    }
    for (; elementIndex + laneCount <= count; elementIndex += laneCount) {
        auto sineVector = highway::Zero(vectorTag);
        auto cosineVector = highway::Zero(vectorTag);
        evaluateFastSineCosineVector(vectorTag, highway::LoadU(vectorTag, anglesRadians + elementIndex), sineVector,
                                     cosineVector);
        if (sinesOut != nullptr) {
            highway::StoreU(sineVector, vectorTag, sinesOut + elementIndex);
        }
        if (cosinesOut != nullptr) {
            highway::StoreU(cosineVector, vectorTag, cosinesOut + elementIndex);
        }
    }
    if (elementIndex < count) {
        const highway::FixedTag<LaneType, 1U> scalarTag;
        for (; elementIndex < count; ++elementIndex) {
            auto sineScalar = highway::Zero(scalarTag);
            auto cosineScalar = highway::Zero(scalarTag);
            evaluateFastSineCosineVector(scalarTag, highway::Set(scalarTag, anglesRadians[elementIndex]), sineScalar,
                                         cosineScalar);
            if (sinesOut != nullptr) {
                sinesOut[elementIndex] = highway::GetLane(sineScalar);
            }
            if (cosinesOut != nullptr) {
                cosinesOut[elementIndex] = highway::GetLane(cosineScalar);
            }
        }
    }
}

} // namespace

namespace detail {

void evaluateHugeAngleSineCosineScalarDouble(double angleRadians, double& sineOut, double& cosineOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 1U> scalarTag;
    const highway::FixedTag<std::int64_t, 1U> signedScalarTag;
    std::int64_t quadrant = 0;
    double reducedAngle = 0.0;
    if (std::abs(angleRadians) < constants::codyWaiteMaximumAngleDouble) {
        const double scaled = angleRadians * constants::twoOverPiDouble;
        const double shifted = scaled + constants::roundingShifterDouble;
        const double quadrantDouble = shifted - constants::roundingShifterDouble;
        quadrant = static_cast<std::int64_t>(std::bit_cast<std::int64_t>(shifted) -
                                             std::bit_cast<std::int64_t>(constants::roundingShifterDouble));
        const double firstReduced = angleRadians - quadrantDouble * constants::piHalfPartOneDouble;
        const double secondReduced = firstReduced - quadrantDouble * constants::piHalfPartTwoDouble;
        reducedAngle = secondReduced - quadrantDouble * constants::piHalfPartThreeDouble;
    } else {
        reduceHugeAnglePayneHanekScalar(angleRadians, quadrant, reducedAngle);
    }
    auto sineVector = highway::Zero(scalarTag);
    auto cosineVector = highway::Zero(scalarTag);
    evaluateReducedSineCosineVector(scalarTag, highway::Set(scalarTag, reducedAngle),
                                    highway::Set(signedScalarTag, quadrant), sineVector, cosineVector);
    sineOut = highway::GetLane(sineVector);
    cosineOut = highway::GetLane(cosineVector);
}

} // namespace detail

void evaluateFastSineCosineBatch(const float* anglesRadians, float* sinesOut, float* cosinesOut,
                                 std::size_t count) noexcept {
    evaluateFastSineCosineBatchTemplate(anglesRadians, sinesOut, cosinesOut, count);
}

void evaluateFastSineCosineBatch(const double* anglesRadians, double* sinesOut, double* cosinesOut,
                                 std::size_t count) noexcept {
    evaluateFastSineCosineBatchTemplate(anglesRadians, sinesOut, cosinesOut, count);
}

} // namespace derivean::engine::fastMathematics
