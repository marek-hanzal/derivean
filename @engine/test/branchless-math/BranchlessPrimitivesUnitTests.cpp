// Exhaustive unit and edge-case tests for @engine/src/branchless-math primitives (NaN, -0.0, +0.0, +/-inf, subnormals,
// boundary thresholds, UINT32_MAX, INT32_MIN, and all 65,536 IEEE-754 binary16 encodings).
#include "branchless-math/BranchlessEngineParityHelpers.hpp"
#include "branchless-math/BranchlessMathTests.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace derivean::engine::test {

[[nodiscard]] bool checkBranchlessEngineParityAndBenchmarks();

namespace {

[[nodiscard]] std::uint16_t referenceEncodeFloatToBinary16Branched(float value) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(value);
    const auto signBit = static_cast<std::uint16_t>((bits >> 16U) & 0x8000U);
    const std::int32_t exponentField = static_cast<std::int32_t>((bits >> 23U) & 0xFFU) - 127 + 15;
    const std::uint32_t mantissaField = bits & 0x007FFFFFU;
    if (exponentField <= 0) {
        if (exponentField < -10) {
            return signBit;
        }
        const std::uint32_t shifted = (mantissaField | 0x00800000U) >> static_cast<std::uint32_t>(14 - exponentField);
        return static_cast<std::uint16_t>(signBit | ((shifted + 1U) >> 1U));
    }
    if (exponentField >= 31) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    const std::uint32_t rounded = (mantissaField + 0x00001000U) >> 13U;
    if (rounded == 0x0400U) {
        return static_cast<std::uint16_t>(signBit | (static_cast<std::uint32_t>(exponentField + 1) << 10U));
    }
    return static_cast<std::uint16_t>(signBit | (static_cast<std::uint32_t>(exponentField) << 10U) | rounded);
}

[[nodiscard]] bool checkSelectionAndSmoothStepEdgeCases() noexcept {
    using namespace branchlessMath;
    const float quietNanFloat = std::numeric_limits<float>::quiet_NaN();
    const float positiveInfinityFloat = std::numeric_limits<float>::infinity();
    const float negativeInfinityFloat = -positiveInfinityFloat;
    const float subnormalFloat = std::numeric_limits<float>::denorm_min();
    const double quietNanDouble = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinityDouble = std::numeric_limits<double>::infinity();
    const double subnormalDouble = std::numeric_limits<double>::denorm_min();

    if (selectBranchlessFloat(true, 3.5f, -2.0f) != 3.5f || selectBranchlessFloat(false, 3.5f, -2.0f) != -2.0f ||
        selectBranchlessDouble(true, 7.25, -4.5) != 7.25 || selectBranchlessDouble(false, 7.25, -4.5) != -4.5 ||
        selectBranchlessUint32(true, std::numeric_limits<std::uint32_t>::max(), 1U) !=
            std::numeric_limits<std::uint32_t>::max() ||
        selectBranchlessInt32(true, std::numeric_limits<std::int32_t>::min(), 0) !=
            std::numeric_limits<std::int32_t>::min()) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: selectBranchless basic checks failed\n");
        return false;
    }

    if (isFiniteFloatBranchless(quietNanFloat) || isFiniteFloatBranchless(positiveInfinityFloat) ||
        isFiniteFloatBranchless(negativeInfinityFloat) || !isFiniteFloatBranchless(-0.0f) ||
        !isFiniteFloatBranchless(subnormalFloat) || isFiniteDoubleBranchless(quietNanDouble) ||
        isFiniteDoubleBranchless(positiveInfinityDouble) || !isFiniteDoubleBranchless(-0.0) ||
        !isFiniteDoubleBranchless(subnormalDouble)) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: isFinite edge-case checks failed\n");
        return false;
    }

    if (clampFiniteBranchless(quietNanFloat, 0.0f, 1.0f, 0.25f) != 0.25f ||
        clampFiniteBranchless(positiveInfinityFloat, 0.0f, 1.0f, 0.25f) != 0.25f ||
        clampFiniteBranchless(negativeInfinityFloat, 0.0f, 1.0f, 0.25f) != 0.25f ||
        clampFiniteBranchless(subnormalFloat, 0.0f, 1.0f, 0.25f) != subnormalFloat ||
        std::bit_cast<std::uint32_t>(clampFiniteBranchless(-0.0f, 0.0f, 1.0f, 0.25f)) !=
            std::bit_cast<std::uint32_t>(-0.0f) ||
        std::bit_cast<std::uint64_t>(sanitizeNonNegativeBranchlessDouble(-0.0)) != 0ULL ||
        sanitizeNonNegativeBranchlessDouble(quietNanDouble) != 0.0 ||
        sanitizeNonNegativeBranchlessDouble(positiveInfinityDouble) != 0.0 ||
        sanitizeNonNegativeBranchlessDouble(subnormalDouble) != subnormalDouble) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: clampFinite/sanitize edge-case checks failed\n");
        return false;
    }

    if (stepThresholdBranchless(0.5f, 0.5f) != 1.0f || stepThresholdBranchless(0.5f, 0.4999999f) != 0.0f ||
        stepThresholdBranchless(0.5f, quietNanFloat) != 0.0f ||
        evaluateHermiteSmoothStepBranchless(0.25, 0.75, 0.25) != 0.0 ||
        evaluateHermiteSmoothStepBranchless(0.25, 0.75, 0.75) != 1.0 ||
        evaluateHermiteSmoothStepBranchless(0.25, 0.75, 0.50) != 0.5 ||
        evaluateHermiteSmoothStepBranchless(0.2, 0.8, quietNanDouble) != 0.0 ||
        evaluateHermiteSmoothStepBranchless(0.2, 0.8, positiveInfinityDouble) != 0.0 ||
        evaluateHermiteSmoothStepBranchless(0.8, 0.2, 0.2) != 1.0 ||
        evaluateHermiteSmoothStepBranchless(0.8, 0.2, 0.1) != 0.0) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: step/smoothstep edge-case checks failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool checkBitMathAndBinary16Exhaustive() noexcept {
    using namespace branchlessMath;
    if (signBitMaskFloat(-0.0f) != 0x80000000U || signBitMaskFloat(0.0f) != 0U || clearSignBitFloat(-3.25f) != 3.25f ||
        std::bit_cast<std::uint32_t>(copySignBitBranchlessFloat(1.5f, -0.0f)) != std::bit_cast<std::uint32_t>(-1.5f) ||
        negateIfBranchlessDouble(true, 4.5) != -4.5 || negateIfBranchlessDouble(false, 4.5) != 4.5 ||
        canonicalizeFiniteNonZeroFloatBits(-0.0f) != 0U ||
        canonicalizeFiniteNonZeroDoubleBits(std::numeric_limits<double>::quiet_NaN()) != 0ULL ||
        absoluteSignedInt32ToUint32Branchless(std::numeric_limits<std::int32_t>::min()) != 2147483648U ||
        absoluteSignedInt32ToUint32Branchless(-42) != 42U || absoluteSignedInt32ToUint32Branchless(42) != 42U) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: sign/bit-math checks failed\n");
        return false;
    }

    for (std::int32_t coordinate = -1025; coordinate <= 1025; ++coordinate) {
        const std::int32_t quotient = coordinate / 8;
        const std::int32_t remainder = coordinate % 8;
        const std::int32_t expectedFloor = (remainder < 0) ? (quotient - 1) : quotient;
        if (floorDivideSignedByPowerOfTwo(coordinate, 3U) != expectedFloor) {
            std::fprintf(stderr, "[FAIL] BranchlessPrimitives: floorDivide mismatch at %d\n", coordinate);
            return false;
        }
    }
    if (floorDivideSignedByPowerOfTwo(std::numeric_limits<std::int32_t>::min(), 3U) != -268435456) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: floorDivide INT32_MIN mismatch\n");
        return false;
    }

    // Exhaustive bit-for-bit verification across all 65,536 IEEE-754 binary16 bit patterns.
    for (std::uint32_t halfValue = 0U; halfValue <= 0xFFFFU; ++halfValue) {
        const auto halfBits = static_cast<std::uint16_t>(halfValue);
        const float expectedFloat = branchlessBenchmark::decodeBinary16BranchedReference(halfBits);
        const float actualFloat = decodeBinary16ToFloatBranchless(halfBits);
        if (std::bit_cast<std::uint32_t>(expectedFloat) != std::bit_cast<std::uint32_t>(actualFloat)) {
            std::fprintf(stderr, "[FAIL] BranchlessPrimitives: binary16 decode bit mismatch at 0x%04X\n", halfValue);
            return false;
        }
        const std::uint16_t expectedEncoded = referenceEncodeFloatToBinary16Branched(expectedFloat);
        const std::uint16_t actualEncoded = encodeFloatToBinary16Branchless(expectedFloat);
        if (expectedEncoded != actualEncoded) {
            std::fprintf(
                stderr,
                "[FAIL] BranchlessPrimitives: binary16 encode mismatch at 0x%04X (expected=0x%04X actual=0x%04X)\n",
                halfValue, expectedEncoded, actualEncoded);
            return false;
        }
    }

    // Test rounding carry into exponent, subnormals, underflow, overflow, and non-finite inputs for binary16 encode.
    const std::array<float, 14U> encodeStressValues{
        0.0f,
        -0.0f,
        std::numeric_limits<float>::denorm_min(),
        -std::numeric_limits<float>::denorm_min(),
        5.9604645e-8f,
        6.1035156e-5f,
        65504.0f,
        -65504.0f,
        65520.0f,
        1.0e20f,
        -1.0e20f,
        std::numeric_limits<float>::infinity(),
        -std::numeric_limits<float>::infinity(),
        std::bit_cast<float>(0x3F7FF800U), // 1.0 - 2^-12 -> rounds up with mantissa carry 0x0400
    };
    for (const float testValue : encodeStressValues) {
        if (encodeFloatToBinary16Branchless(testValue) != referenceEncodeFloatToBinary16Branched(testValue)) {
            std::fprintf(stderr, "[FAIL] BranchlessPrimitives: binary16 encode stress mismatch for %g\n", testValue);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkClassificationAndLookupEdgeCases() noexcept {
    using namespace branchlessMath;
    constexpr std::array<float, 5U> lookupValues{0.0f, 10.0f, 20.0f, 40.0f, 80.0f};
    if (piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, -1.0f) != 0.0f ||
        piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, 0.0f) != 0.0f ||
        piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, 2.5f) != 30.0f ||
        piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, 4.0f) != 80.0f ||
        piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, 9.0f) != 80.0f ||
        piecewiseLinearLookupBranchless(lookupValues, 0.0f, 4.0f, std::numeric_limits<float>::quiet_NaN()) != 0.0f) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: piecewiseLinearLookup checks failed\n");
        return false;
    }

    // Verify exact unorm8 quantization parity against std::lround around every halfway boundary (k + 0.5)/255.
    for (std::uint32_t step = 0U; step < 256U; ++step) {
        const float midpoint = (static_cast<float>(step) + 0.5f) / 255.0f;
        float cursor = std::nextafter(std::nextafter(midpoint, -1.0f), -1.0f);
        for (int offset = -2; offset <= 2; ++offset) {
            const auto expectedByte =
                static_cast<std::uint32_t>(std::lround(std::clamp(cursor, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
            const std::uint32_t actualByte = quantizeUnorm8Branchless(cursor);
            if (expectedByte != actualByte) {
                std::fprintf(stderr, "[FAIL] BranchlessPrimitives: quantizeUnorm8 mismatch at step=%u offset=%d\n",
                             step, offset);
                return false;
            }
            cursor = std::nextafter(cursor, 2.0f);
        }
    }
    if (quantizeUnorm8Branchless(std::numeric_limits<float>::quiet_NaN()) != 0U ||
        quantizeUnorm8Branchless(-0.0f) != 0U || quantizeUnorm8Branchless(2.0f) != 255U) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: quantizeUnorm8 non-finite/bounds check failed\n");
        return false;
    }

    std::uint8_t winningClass = 1U;
    double winningScore = 0.50;
    std::uint8_t runnerUpClass = 1U;
    double runnerUpScore = 0.0;
    updateTopTwoCandidatesBranchlessUint8Double(2U, 0.40, winningClass, winningScore, runnerUpClass, runnerUpScore);
    updateTopTwoCandidatesBranchlessUint8Double(3U, 0.80, winningClass, winningScore, runnerUpClass, runnerUpScore);
    updateTopTwoCandidatesBranchlessUint8Double(3U, 0.70, winningClass, winningScore, runnerUpClass, runnerUpScore);
    updateTopTwoCandidatesBranchlessUint8Double(4U, std::numeric_limits<double>::quiet_NaN(), winningClass,
                                                winningScore, runnerUpClass, runnerUpScore);
    if (winningClass != 3U || winningScore != 0.80 || runnerUpClass != 1U || runnerUpScore != 0.50) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: updateTopTwoCandidates check failed\n");
        return false;
    }
    return true;
}

} // namespace

bool checkBranchlessMath() {
    const bool primitivesPassed = checkSelectionAndSmoothStepEdgeCases() && checkBitMathAndBinary16Exhaustive() &&
                                  checkClassificationAndLookupEdgeCases();
    const bool parityAndBenchmarksPassed = checkBranchlessEngineParityAndBenchmarks();
    return primitivesPassed && parityAndBenchmarksPassed;
}

} // namespace derivean::engine::test
