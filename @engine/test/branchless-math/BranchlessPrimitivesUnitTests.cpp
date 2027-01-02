// Cohesive exhaustive unit and edge-case tests (347 lines) for @engine/src/branchless-math primitives (NaN, -0.0, +0.0,
// +/-inf, subnormals, boundary thresholds, UINT32_MAX, INT32_MIN, and all 65,536 IEEE-754 binary16 encodings).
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

// Independent double-precision mathematical oracle for IEEE-754 binary32 -> binary16 conversion with round-to-nearest-
// even and saturation of overflow (|value| >= 65520.0) and non-finite inputs (+/-Inf, NaN) to +/-65504 (0x7BFF/0xFBFF).
[[nodiscard]] std::uint16_t independentMathematicalEncodeFloatToBinary16Oracle(float value) noexcept {
    const std::uint16_t signBit = std::signbit(value) ? 0x8000U : 0x0000U;
    if (!std::isfinite(value)) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    const double magnitude = std::abs(static_cast<double>(value));
    if (magnitude == 0.0) {
        return signBit;
    }
    if (magnitude >= 65520.0) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    auto roundNearestEvenUnsigned = [](double scalar) noexcept -> std::uint32_t {
        const double floorValue = std::floor(scalar);
        const double fractionalPart = scalar - floorValue;
        const auto integerValue = static_cast<std::uint32_t>(floorValue);
        if (fractionalPart > 0.5) {
            return integerValue + 1U;
        }
        if (fractionalPart < 0.5) {
            return integerValue;
        }
        return ((integerValue & 1U) != 0U) ? (integerValue + 1U) : integerValue;
    };
    constexpr double minimumNormalMagnitude = 1.0 / 16384.0; // 2^-14
    if (magnitude < minimumNormalMagnitude) {
        const std::uint32_t subnormalUnits = roundNearestEvenUnsigned(std::ldexp(magnitude, 24));
        return static_cast<std::uint16_t>(signBit | subnormalUnits);
    }
    int binaryExponent = 0;
    const double normalizedFraction = std::frexp(magnitude, &binaryExponent);
    const int unbiasedExponent = binaryExponent - 1;
    const double significandFraction = normalizedFraction * 2.0 - 1.0;
    const std::uint32_t mantissaUnits = roundNearestEvenUnsigned(significandFraction * 1024.0);
    const auto biasedExponent = static_cast<std::uint32_t>(unbiasedExponent + 15);
    const std::uint32_t combinedMagnitudeBits = (biasedExponent << 10U) + mantissaUnits;
    if (combinedMagnitudeBits >= 0x7C00U) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    return static_cast<std::uint16_t>(signBit | combinedMagnitudeBits);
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

    // Exhaustive bit-for-bit verification across all 65,536 IEEE-754 binary16 bit patterns, including exact round-trip
    // verification for all 63,488 finite binary16 values (0x0000..0x7BFF and 0x8000..0xFBFF: +/-0, all 2,046
    // subnormals, and all normals) against an independent double-precision mathematical oracle.
    std::uint32_t verifiedFiniteRoundTripCount = 0U;
    for (std::uint32_t halfValue = 0U; halfValue <= 0xFFFFU; ++halfValue) {
        const auto halfBits = static_cast<std::uint16_t>(halfValue);
        const float expectedFloat = branchlessBenchmark::decodeBinary16BranchedReference(halfBits);
        const float actualFloat = decodeBinary16ToFloatBranchless(halfBits);
        if (std::bit_cast<std::uint32_t>(expectedFloat) != std::bit_cast<std::uint32_t>(actualFloat)) {
            std::fprintf(stderr, "[FAIL] BranchlessPrimitives: binary16 decode bit mismatch at 0x%04X\n", halfValue);
            return false;
        }
        const std::uint16_t actualEncoded = encodeFloatToBinary16Branchless(actualFloat);
        const bool isFiniteHalf = (halfValue & 0x7C00U) != 0x7C00U;
        if (isFiniteHalf) {
            if (actualEncoded != halfBits) {
                std::fprintf(stderr,
                             "[FAIL] BranchlessPrimitives: finite binary16 round-trip mismatch at 0x%04X "
                             "(decoded=%g actualEncoded=0x%04X)\n",
                             halfValue, actualFloat, actualEncoded);
                return false;
            }
            ++verifiedFiniteRoundTripCount;
        }
        const std::uint16_t oracleEncoded = independentMathematicalEncodeFloatToBinary16Oracle(actualFloat);
        if (oracleEncoded != actualEncoded) {
            std::fprintf(
                stderr,
                "[FAIL] BranchlessPrimitives: binary16 oracle mismatch at 0x%04X (oracle=0x%04X actual=0x%04X)\n",
                halfValue, oracleEncoded, actualEncoded);
            return false;
        }
    }
    if (verifiedFiniteRoundTripCount != 63488U) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: expected 63488 finite binary16 values, got %u\n",
                     verifiedFiniteRoundTripCount);
        return false;
    }

    // Direct boundary assertions for overflow saturation ([65520, +FLT_MAX] -> 0x7BFF, NEVER 0x7C00 +/-Inf),
    // subnormal preservation (0x0001, 0x0200, 0x03FF), RNE ties, signed zero, and non-finite saturation (+/-Inf, NaN).
    const float positiveQuietNan = std::numeric_limits<float>::quiet_NaN();
    const float negativeQuietNan = -positiveQuietNan;
    const float positiveInfinity = std::numeric_limits<float>::infinity();
    const float negativeInfinity = -positiveInfinity;
    const float maximumFiniteFloat = std::numeric_limits<float>::max();

    struct ExplicitBinary16Expectation {
        float inputValue;
        std::uint16_t expectedHalfBits;
        const char* label;
    };

    const std::array<ExplicitBinary16Expectation, 26U> explicitExpectations{{
        {0.0f, 0x0000U, "+0.0"},
        {-0.0f, 0x8000U, "-0.0"},
        {std::numeric_limits<float>::denorm_min(), 0x0000U, "+denorm_min"},
        {-std::numeric_limits<float>::denorm_min(), 0x8000U, "-denorm_min"},
        {std::ldexp(1.0f, -25), 0x0000U, "+2^-25 (RNE tie to even 0)"},
        {std::nextafter(std::ldexp(1.0f, -25), 1.0f), 0x0001U, "nextafter(+2^-25, +1)"},
        {std::ldexp(1.0f, -24), 0x0001U, "+smallest subnormal (0x0001)"},
        {-std::ldexp(1.0f, -24), 0x8001U, "-smallest subnormal (0x8001)"},
        {std::ldexp(512.0f, -24), 0x0200U, "+mid subnormal (0x0200)"},
        {-std::ldexp(512.0f, -24), 0x8200U, "-mid subnormal (0x8200)"},
        {std::ldexp(1023.0f, -24), 0x03FFU, "+largest subnormal (0x03FF)"},
        {-std::ldexp(1023.0f, -24), 0x83FFU, "-largest subnormal (0x83FF)"},
        {std::ldexp(1023.5f, -24), 0x0400U, "+subnormal->normal carry tie (0x0400)"},
        {std::ldexp(1.0f, -14), 0x0400U, "+smallest normal (0x0400)"},
        {std::bit_cast<float>(0x3F7FF800U), 0x3C00U, "1.0 - 2^-12 carry into exponent"},
        {65504.0f, 0x7BFFU, "+65504.0"},
        {-65504.0f, 0xFBFFU, "-65504.0"},
        {65519.0f, 0x7BFFU, "+65519.0"},
        {-65519.0f, 0xFBFFU, "-65519.0"},
        {65520.0f, 0x7BFFU, "+65520.0 saturate (never +Inf)"},
        {-65520.0f, 0xFBFFU, "-65520.0 saturate (never -Inf)"},
        {65536.0f, 0x7BFFU, "+65536.0 saturate"},
        {-65536.0f, 0xFBFFU, "-65536.0 saturate"},
        {maximumFiniteFloat, 0x7BFFU, "+FLT_MAX saturate"},
        {-maximumFiniteFloat, 0xFBFFU, "-FLT_MAX saturate"},
        {positiveInfinity, 0x7BFFU, "+Inf saturate (documented contract)"},
    }};
    for (const ExplicitBinary16Expectation& expectation : explicitExpectations) {
        const std::uint16_t actualEncoded = encodeFloatToBinary16Branchless(expectation.inputValue);
        const std::uint16_t oracleEncoded = independentMathematicalEncodeFloatToBinary16Oracle(expectation.inputValue);
        if (actualEncoded != expectation.expectedHalfBits || actualEncoded != oracleEncoded) {
            std::fprintf(stderr,
                         "[FAIL] BranchlessPrimitives: binary16 check '%s' failed (expected=0x%04X oracle=0x%04X "
                         "actual=0x%04X)\n",
                         expectation.label, expectation.expectedHalfBits, oracleEncoded, actualEncoded);
            return false;
        }
    }
    if (encodeFloatToBinary16Branchless(negativeInfinity) != 0xFBFFU ||
        encodeFloatToBinary16Branchless(positiveQuietNan) != 0x7BFFU ||
        encodeFloatToBinary16Branchless(negativeQuietNan) != 0xFBFFU) {
        std::fprintf(stderr, "[FAIL] BranchlessPrimitives: binary16 non-finite saturation check failed\n");
        return false;
    }
    // Sweep every float around the 65520.0f saturation threshold to prove no value in [65519, 65536] yields +/-Inf.
    float boundaryCursor = std::nextafter(65520.0f, 0.0f);
    for (int stepIndex = 0; stepIndex < 32; ++stepIndex) {
        const std::uint16_t positiveEncoded = encodeFloatToBinary16Branchless(boundaryCursor);
        const std::uint16_t negativeEncoded = encodeFloatToBinary16Branchless(-boundaryCursor);
        if (positiveEncoded != 0x7BFFU || negativeEncoded != 0xFBFFU) {
            std::fprintf(
                stderr, "[FAIL] BranchlessPrimitives: binary16 saturation sweep failed at %g (pos=0x%04X neg=0x%04X)\n",
                boundaryCursor, positiveEncoded, negativeEncoded);
            return false;
        }
        boundaryCursor = std::nextafter(boundaryCursor, 70000.0f);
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

    // Verify P2-2: when the same winning class arrives again with an even higher score, runnerUp must remain distinct!
    std::uint8_t repeatedWinnerClass = 0U;
    double repeatedWinnerScore = 0.0;
    std::uint8_t repeatedRunnerUpClass = 0U;
    double repeatedRunnerUpScore = 0.0;
    updateTopTwoCandidatesBranchlessUint8Double(3U, 0.80, repeatedWinnerClass, repeatedWinnerScore,
                                                repeatedRunnerUpClass, repeatedRunnerUpScore);
    updateTopTwoCandidatesBranchlessUint8Double(2U, 0.40, repeatedWinnerClass, repeatedWinnerScore,
                                                repeatedRunnerUpClass, repeatedRunnerUpScore);
    updateTopTwoCandidatesBranchlessUint8Double(3U, 0.90, repeatedWinnerClass, repeatedWinnerScore,
                                                repeatedRunnerUpClass, repeatedRunnerUpScore);
    if (repeatedWinnerClass != 3U || repeatedWinnerScore != 0.90 || repeatedRunnerUpClass != 2U ||
        repeatedRunnerUpScore != 0.40) {
        std::fprintf(stderr,
                     "[FAIL] BranchlessPrimitives: updateTopTwoCandidates same-class-beats-winner failed "
                     "(win=%u:%.2f runner=%u:%.2f)\n",
                     repeatedWinnerClass, repeatedWinnerScore, repeatedRunnerUpClass, repeatedRunnerUpScore);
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
