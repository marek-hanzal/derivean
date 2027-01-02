#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/FastMathematicsTests.hpp"

#include "fast-mathematics/FastMathematicsBenchmark.hpp"
#include "fast-mathematics/FastPowerAndArcTangentTests.hpp"
#include "fast-mathematics/fn/FastExponential.hpp"
#include "fast-mathematics/fn/FastLogarithm.hpp"
#include "fast-mathematics/fn/FastPower.hpp"
#include "fast-mathematics/fn/FastSineCosine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::engine::test {
namespace {

template <class LaneType> [[nodiscard]] bool checkExponentialAccuracyAndEdges(const char* precisionLabel) {
    constexpr bool isSinglePrecision = (sizeof(LaneType) == 4U);
    constexpr double minimumArgument = isSinglePrecision ? -87.0 : -708.0;
    constexpr double maximumArgument = isSinglePrecision ? 88.0 : 709.0;
    constexpr std::size_t sampleCount = 8192U;

    std::vector<LaneType> inputs(sampleCount);
    std::vector<LaneType> batchOutputs(sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double fraction = static_cast<double>(sampleIndex) / static_cast<double>(sampleCount - 1U);
        inputs[sampleIndex] = static_cast<LaneType>(minimumArgument + (maximumArgument - minimumArgument) * fraction);
    }
    fastMathematics::evaluateFastExponentialBatch(inputs.data(), batchOutputs.data(), sampleCount);

    double maximumRelativeError = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const LaneType scalarValue = fastMathematics::evaluateFastExponential(inputs[sampleIndex]);
        if (extractFloatingPointBitPattern(scalarValue) != extractFloatingPointBitPattern(batchOutputs[sampleIndex])) {
            std::printf("FastMathematics exponential scalar/SIMD bit mismatch (%s) at index %zu\n", precisionLabel,
                        sampleIndex);
            return false;
        }
        const double referenceValue = std::exp(static_cast<double>(inputs[sampleIndex]));
        const double relativeError =
            std::abs(static_cast<double>(batchOutputs[sampleIndex]) - referenceValue) / referenceValue;
        maximumRelativeError = std::max(maximumRelativeError, relativeError);
    }

    const LaneType zeroResult = fastMathematics::evaluateFastExponential(static_cast<LaneType>(0.0));
    const LaneType underflowResult =
        fastMathematics::evaluateFastExponential(static_cast<LaneType>(isSinglePrecision ? -150.0 : -1000.0));
    const LaneType overflowResult =
        fastMathematics::evaluateFastExponential(static_cast<LaneType>(isSinglePrecision ? 100.0 : 800.0));
    const LaneType negativeInfinityResult =
        fastMathematics::evaluateFastExponential(-std::numeric_limits<LaneType>::infinity());
    const LaneType positiveInfinityResult =
        fastMathematics::evaluateFastExponential(std::numeric_limits<LaneType>::infinity());
    const LaneType quietNotANumberResult =
        fastMathematics::evaluateFastExponential(std::numeric_limits<LaneType>::quiet_NaN());

    const bool edgesValid =
        (extractFloatingPointBitPattern(zeroResult) == extractFloatingPointBitPattern(static_cast<LaneType>(1.0))) &&
        (underflowResult == 0.0) && std::isinf(overflowResult) && (overflowResult > 0.0) &&
        (negativeInfinityResult == 0.0) && std::isinf(positiveInfinityResult) && (positiveInfinityResult > 0.0) &&
        std::isnan(quietNotANumberResult);

    std::printf("FastMathematics exp (%s): maxRelativeError=%.3e (limit %.1e) edges=%s\n", precisionLabel,
                maximumRelativeError, maximumAllowedFastMathematicsError, edgesValid ? "PASS" : "FAIL");
    return edgesValid && (maximumRelativeError < maximumAllowedFastMathematicsError);
}

template <class LaneType> [[nodiscard]] bool checkLogarithmAccuracyAndEdges(const char* precisionLabel) {
    constexpr bool isSinglePrecision = (sizeof(LaneType) == 4U);
    constexpr double minimumLogarithmExponent = isSinglePrecision ? -85.0 : -680.0;
    constexpr double maximumLogarithmExponent = isSinglePrecision ? 85.0 : 680.0;
    constexpr std::size_t sampleCount = 8192U;

    std::vector<LaneType> inputs(sampleCount);
    std::vector<LaneType> batchOutputs(sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double fraction = static_cast<double>(sampleIndex) / static_cast<double>(sampleCount - 1U);
        if (sampleIndex < 2048U) {
            inputs[sampleIndex] = static_cast<LaneType>(0.5 + 1.5 * (static_cast<double>(sampleIndex) / 2047.0));
        } else {
            inputs[sampleIndex] = static_cast<LaneType>(
                std::exp(minimumLogarithmExponent + (maximumLogarithmExponent - minimumLogarithmExponent) * fraction));
        }
    }
    fastMathematics::evaluateFastNaturalLogarithmBatch(inputs.data(), batchOutputs.data(), sampleCount);

    double maximumError = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const LaneType scalarValue = fastMathematics::evaluateFastNaturalLogarithm(inputs[sampleIndex]);
        if (extractFloatingPointBitPattern(scalarValue) != extractFloatingPointBitPattern(batchOutputs[sampleIndex])) {
            std::printf("FastMathematics logarithm scalar/SIMD bit mismatch (%s) at index %zu\n", precisionLabel,
                        sampleIndex);
            return false;
        }
        const double referenceValue = std::log(static_cast<double>(inputs[sampleIndex]));
        const double denominator = std::max(1.0, std::abs(referenceValue));
        const double error = std::abs(static_cast<double>(batchOutputs[sampleIndex]) - referenceValue) / denominator;
        maximumError = std::max(maximumError, error);
    }

    const LaneType subnormalInput = static_cast<LaneType>(isSinglePrecision ? 1.0e-42f : 1.0e-315);
    const double subnormalReference = std::log(static_cast<double>(subnormalInput));
    const double subnormalError =
        std::abs(static_cast<double>(fastMathematics::evaluateFastNaturalLogarithm(subnormalInput)) -
                 subnormalReference) /
        std::abs(subnormalReference);

    const LaneType oneResult = fastMathematics::evaluateFastNaturalLogarithm(static_cast<LaneType>(1.0));
    const LaneType zeroResult = fastMathematics::evaluateFastNaturalLogarithm(static_cast<LaneType>(0.0));
    const LaneType negativeResult = fastMathematics::evaluateFastNaturalLogarithm(static_cast<LaneType>(-2.5));
    const LaneType infinityResult =
        fastMathematics::evaluateFastNaturalLogarithm(std::numeric_limits<LaneType>::infinity());
    const LaneType quietNotANumberResult =
        fastMathematics::evaluateFastNaturalLogarithm(std::numeric_limits<LaneType>::quiet_NaN());

    const bool edgesValid =
        (extractFloatingPointBitPattern(oneResult) == extractFloatingPointBitPattern(static_cast<LaneType>(0.0))) &&
        std::isinf(zeroResult) && (zeroResult < 0.0) && std::isnan(negativeResult) && std::isinf(infinityResult) &&
        (infinityResult > 0.0) && std::isnan(quietNotANumberResult) &&
        (subnormalError < maximumAllowedFastMathematicsError);

    std::printf("FastMathematics log (%s): maxError=%.3e subnormalError=%.3e (limit %.1e) edges=%s\n", precisionLabel,
                maximumError, subnormalError, maximumAllowedFastMathematicsError, edgesValid ? "PASS" : "FAIL");
    return edgesValid && (maximumError < maximumAllowedFastMathematicsError);
}

template <class LaneType> [[nodiscard]] bool checkSineCosineAccuracyAndEdges(const char* precisionLabel) {
    constexpr bool isSinglePrecision = (sizeof(LaneType) == 4U);
    constexpr double sweepLimit = isSinglePrecision ? 50'000.0 : 10'000'000.0;
    constexpr std::size_t sampleCount = 8192U;

    std::vector<LaneType> angles(sampleCount);
    std::vector<LaneType> batchSines(sampleCount);
    std::vector<LaneType> batchCosines(sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double fraction = static_cast<double>(sampleIndex) / static_cast<double>(sampleCount - 1U);
        angles[sampleIndex] = static_cast<LaneType>(-sweepLimit + 2.0 * sweepLimit * fraction);
    }
    angles[0U] = static_cast<LaneType>(0.0);
    angles[1U] = static_cast<LaneType>(isSinglePrecision ? 250'000.0f : 500'000'000.0);
    angles[2U] = static_cast<LaneType>(isSinglePrecision ? -1.5e7f : -1.0e15);
    angles[3U] = static_cast<LaneType>(isSinglePrecision ? 1.0e20f : 1.0e100);
    fastMathematics::evaluateFastSineCosineBatch(angles.data(), batchSines.data(), batchCosines.data(), sampleCount);

    double maximumAbsoluteError = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const auto scalarPair = fastMathematics::evaluateFastSineCosine(angles[sampleIndex]);
        if (extractFloatingPointBitPattern(scalarPair.sine) !=
                extractFloatingPointBitPattern(batchSines[sampleIndex]) ||
            extractFloatingPointBitPattern(scalarPair.cosine) !=
                extractFloatingPointBitPattern(batchCosines[sampleIndex])) {
            std::printf("FastMathematics sincos scalar/SIMD bit mismatch (%s) at index %zu\n", precisionLabel,
                        sampleIndex);
            return false;
        }
        const double exactAngle = static_cast<double>(angles[sampleIndex]);
        const double sineError = std::abs(static_cast<double>(batchSines[sampleIndex]) - std::sin(exactAngle));
        const double cosineError = std::abs(static_cast<double>(batchCosines[sampleIndex]) - std::cos(exactAngle));
        maximumAbsoluteError = std::max(maximumAbsoluteError, std::max(sineError, cosineError));
    }

    const auto zeroPair = fastMathematics::evaluateFastSineCosine(static_cast<LaneType>(0.0));
    const auto infinityPair = fastMathematics::evaluateFastSineCosine(std::numeric_limits<LaneType>::infinity());
    const auto quietNotANumberPair =
        fastMathematics::evaluateFastSineCosine(std::numeric_limits<LaneType>::quiet_NaN());
    const bool edgesValid =
        (extractFloatingPointBitPattern(zeroPair.sine) == extractFloatingPointBitPattern(static_cast<LaneType>(0.0))) &&
        (extractFloatingPointBitPattern(zeroPair.cosine) ==
         extractFloatingPointBitPattern(static_cast<LaneType>(1.0))) &&
        std::isnan(infinityPair.sine) && std::isnan(infinityPair.cosine) && std::isnan(quietNotANumberPair.sine) &&
        std::isnan(quietNotANumberPair.cosine);

    std::printf("FastMathematics sincos (%s): maxAbsoluteError=%.3e (limit %.1e) edges=%s\n", precisionLabel,
                maximumAbsoluteError, maximumAllowedFastMathematicsError, edgesValid ? "PASS" : "FAIL");
    return edgesValid && (maximumAbsoluteError < maximumAllowedFastMathematicsError);
}

[[nodiscard]] bool checkMixedLanesAndOddTailBitExactness() {
    constexpr float quietNotANumberFloat = std::numeric_limits<float>::quiet_NaN();
    constexpr float infinityFloat = std::numeric_limits<float>::infinity();
    const std::array<float, 8U> mixedExponents{1.25f, quietNotANumberFloat, -3.5f, infinityFloat, 0.0f, -95.0f, 42.75f,
                                               100.0f};
    std::array<float, 8U> mixedExponentialOutputs{};
    fastMathematics::evaluateFastExponentialBatch(mixedExponents.data(), mixedExponentialOutputs.data(), 8U);
    for (const std::size_t index : {0U, 2U, 4U, 5U, 6U}) {
        if (extractFloatingPointBitPattern(mixedExponentialOutputs[index]) !=
            extractFloatingPointBitPattern(fastMathematics::evaluateFastExponential(mixedExponents[index]))) {
            return false;
        }
    }

    const std::array<float, 8U> mixedLogarithmInputs{1.5f,   -1.0f,        0.75f, 0.0f, 1.0e-42f, quietNotANumberFloat,
                                                     12.34f, infinityFloat};
    std::array<float, 8U> mixedLogarithmOutputs{};
    fastMathematics::evaluateFastNaturalLogarithmBatch(mixedLogarithmInputs.data(), mixedLogarithmOutputs.data(), 8U);
    for (const std::size_t index : {0U, 2U, 4U, 6U}) {
        if (extractFloatingPointBitPattern(mixedLogarithmOutputs[index]) !=
            extractFloatingPointBitPattern(
                fastMathematics::evaluateFastNaturalLogarithm(mixedLogarithmInputs[index]))) {
            return false;
        }
    }

    const std::array<double, 4U> mixedBases{2.75, -2.0, 0.35, 1.0};
    const std::array<double, 4U> mixedPowers{3.25, 3.0, -4.5, std::numeric_limits<double>::quiet_NaN()};
    std::array<double, 4U> mixedPowerOutputs{};
    fastMathematics::evaluateFastPowerBatch(mixedBases.data(), mixedPowers.data(), mixedPowerOutputs.data(), 4U);
    for (std::size_t index = 0U; index < 4U; ++index) {
        if (extractFloatingPointBitPattern(mixedPowerOutputs[index]) !=
            extractFloatingPointBitPattern(fastMathematics::evaluateFastPower(mixedBases[index], mixedPowers[index]))) {
            return false;
        }
    }

    constexpr std::array<std::size_t, 8U> oddLengths{1U, 2U, 3U, 5U, 7U, 13U, 17U, 31U};
    for (const std::size_t length : oddLengths) {
        std::vector<double> inputs(length + 1U);
        std::vector<double> outputs(length + 1U);
        for (std::size_t index = 0U; index <= length; ++index) {
            inputs[index] = -3.7 + 0.41 * static_cast<double>(index);
        }
        fastMathematics::evaluateFastExponentialBatch(inputs.data() + 1U, outputs.data() + 1U, length);
        for (std::size_t index = 0U; index < length; ++index) {
            if (extractFloatingPointBitPattern(outputs[index + 1U]) !=
                extractFloatingPointBitPattern(fastMathematics::evaluateFastExponential(inputs[index + 1U]))) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool checkFastMathematics() {
    return checkExponentialAccuracyAndEdges<float>("float") && checkExponentialAccuracyAndEdges<double>("double") &&
           checkLogarithmAccuracyAndEdges<float>("float") && checkLogarithmAccuracyAndEdges<double>("double") &&
           checkSineCosineAccuracyAndEdges<float>("float") && checkSineCosineAccuracyAndEdges<double>("double") &&
           checkFastPowerAndArcTangent() && checkMixedLanesAndOddTailBitExactness() &&
           checkFastMathematicsBenchmarkAgainstStandardLibrary();
}

} // namespace derivean::engine::test
