#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/FastPowerAndArcTangentTests.hpp"

#include "fast-mathematics/fn/FastArcTangent.hpp"
#include "fast-mathematics/fn/FastPower.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::engine::test {
namespace {

template <class LaneType> [[nodiscard]] bool checkPowerAccuracyAndEdges(const char* precisionLabel) {
    constexpr bool isSinglePrecision = (sizeof(LaneType) == 4U);
    constexpr std::size_t sampleCount = 4096U;
    std::vector<LaneType> bases(sampleCount);
    std::vector<LaneType> exponents(sampleCount);
    std::vector<LaneType> batchOutputs(sampleCount);

    std::uint64_t generatorState = 0x9E3779B97F4A7C15ULL;
    const auto nextUnitDouble = [&]() noexcept -> double {
        generatorState = generatorState * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(generatorState >> 11U) * (1.0 / 9007199254740992.0);
    };

    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double logarithmOfBase =
            (isSinglePrecision ? -20.0 : -150.0) + (isSinglePrecision ? 40.0 : 300.0) * nextUnitDouble();
        const double baseValue = std::exp(logarithmOfBase);
        const double maximumSafeExponent =
            (isSinglePrecision ? 80.0 : 650.0) / std::max(std::abs(logarithmOfBase), 0.25);
        const double exponentValue = (-1.0 + 2.0 * nextUnitDouble()) * std::min(maximumSafeExponent, 200.0);
        bases[sampleIndex] = static_cast<LaneType>(baseValue);
        exponents[sampleIndex] = static_cast<LaneType>(exponentValue);
    }
    bases[0U] = static_cast<LaneType>(1.1);
    exponents[0U] = static_cast<LaneType>(500.0);
    bases[1U] = static_cast<LaneType>(1.0001);
    exponents[1U] = static_cast<LaneType>(50'000.0);
    bases[2U] = static_cast<LaneType>(3.0);
    exponents[2U] = static_cast<LaneType>(50.0);
    bases[3U] = static_cast<LaneType>(0.70710678);
    exponents[3U] = static_cast<LaneType>(100.0);
    fastMathematics::evaluateFastPowerBatch(bases.data(), exponents.data(), batchOutputs.data(), sampleCount);

    double maximumRelativeError = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const LaneType scalarValue = fastMathematics::evaluateFastPower(bases[sampleIndex], exponents[sampleIndex]);
        if (extractFloatingPointBitPattern(scalarValue) != extractFloatingPointBitPattern(batchOutputs[sampleIndex])) {
            std::printf("FastMathematics pow scalar/SIMD bit mismatch (%s) at index %zu\n", precisionLabel,
                        sampleIndex);
            return false;
        }
        const double referenceValue =
            std::pow(static_cast<double>(bases[sampleIndex]), static_cast<double>(exponents[sampleIndex]));
        if (!std::isfinite(referenceValue) || referenceValue < (isSinglePrecision ? 1.0e-37 : 1.0e-300) ||
            referenceValue > (isSinglePrecision ? 1.0e37 : 1.0e300)) {
            continue;
        }
        const double relativeError =
            std::abs(static_cast<double>(batchOutputs[sampleIndex]) - referenceValue) / referenceValue;
        maximumRelativeError = std::max(maximumRelativeError, relativeError);
    }

    std::vector<LaneType> constantExponentOutputs(sampleCount);
    constexpr LaneType sharedExponent = static_cast<LaneType>(0.55);
    fastMathematics::evaluateFastPowerScalarExponentBatch(bases.data(), sharedExponent, constantExponentOutputs.data(),
                                                          sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        if (extractFloatingPointBitPattern(constantExponentOutputs[sampleIndex]) !=
            extractFloatingPointBitPattern(fastMathematics::evaluateFastPower(bases[sampleIndex], sharedExponent))) {
            std::printf("FastMathematics scalar-exponent pow mismatch (%s)\n", precisionLabel);
            return false;
        }
    }

    const LaneType oddNegativeBase =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(-2.0), static_cast<LaneType>(3.0));
    const LaneType evenNegativeBase =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(-2.0), static_cast<LaneType>(4.0));
    const LaneType fractionalNegativeBase =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(-2.0), static_cast<LaneType>(0.5));
    const LaneType zeroToZero =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(0.0), static_cast<LaneType>(0.0));
    const LaneType zeroToPositive =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(0.0), static_cast<LaneType>(2.5));
    const LaneType zeroToNegative =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(0.0), static_cast<LaneType>(-2.5));
    const LaneType oneToNotANumber =
        fastMathematics::evaluateFastPower(static_cast<LaneType>(1.0), std::numeric_limits<LaneType>::quiet_NaN());

    const bool edgesValid =
        (std::abs(static_cast<double>(oddNegativeBase) + 8.0) < 1.0e-5) &&
        (std::abs(static_cast<double>(evenNegativeBase) - 16.0) < 1.0e-5) && std::isnan(fractionalNegativeBase) &&
        (extractFloatingPointBitPattern(zeroToZero) == extractFloatingPointBitPattern(static_cast<LaneType>(1.0))) &&
        (zeroToPositive == 0.0) && std::isinf(zeroToNegative) && (zeroToNegative > 0.0) &&
        (extractFloatingPointBitPattern(oneToNotANumber) == extractFloatingPointBitPattern(static_cast<LaneType>(1.0)));

    std::printf("FastMathematics pow (%s): maxRelativeError=%.3e (limit %.1e) edges=%s\n", precisionLabel,
                maximumRelativeError, maximumAllowedFastMathematicsError, edgesValid ? "PASS" : "FAIL");
    return edgesValid && (maximumRelativeError < maximumAllowedFastMathematicsError);
}

template <class LaneType> [[nodiscard]] bool checkArcTangentAccuracyAndEdges(const char* precisionLabel) {
    constexpr std::size_t sampleCount = 4096U;
    std::vector<LaneType> inputsY(sampleCount);
    std::vector<LaneType> inputsX(sampleCount);
    std::vector<LaneType> batchOutputs(sampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double angle = -3.14159265358979323846 + (6.28318530717958647692 * static_cast<double>(sampleIndex)) /
                                                           static_cast<double>(sampleCount);
        const double radius = ((sampleIndex % 5U) == 0U) ? 1.0e-6 : (((sampleIndex % 5U) == 1U) ? 1.0e6 : 1.0);
        inputsY[sampleIndex] = static_cast<LaneType>(radius * std::sin(angle));
        inputsX[sampleIndex] = static_cast<LaneType>(radius * std::cos(angle));
    }
    fastMathematics::evaluateFastTwoArgumentArcTangentBatch(inputsY.data(), inputsX.data(), batchOutputs.data(),
                                                            sampleCount);

    double maximumAbsoluteError = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const LaneType scalarValue =
            fastMathematics::evaluateFastTwoArgumentArcTangent(inputsY[sampleIndex], inputsX[sampleIndex]);
        if (extractFloatingPointBitPattern(scalarValue) != extractFloatingPointBitPattern(batchOutputs[sampleIndex])) {
            std::printf("FastMathematics atan2 scalar/SIMD bit mismatch (%s) at index %zu\n", precisionLabel,
                        sampleIndex);
            return false;
        }
        const double referenceValue =
            std::atan2(static_cast<double>(inputsY[sampleIndex]), static_cast<double>(inputsX[sampleIndex]));
        const double absoluteError = std::abs(static_cast<double>(batchOutputs[sampleIndex]) - referenceValue);
        maximumAbsoluteError = std::max(maximumAbsoluteError, absoluteError);
    }

    const LaneType positiveZero = static_cast<LaneType>(0.0);
    const LaneType negativeZero = static_cast<LaneType>(-0.0);
    const LaneType infinity = std::numeric_limits<LaneType>::infinity();
    const LaneType quietNotANumber = std::numeric_limits<LaneType>::quiet_NaN();
    const bool edgesValid =
        (extractFloatingPointBitPattern(fastMathematics::evaluateFastTwoArgumentArcTangent(
             positiveZero, positiveZero)) == extractFloatingPointBitPattern(positiveZero)) &&
        (extractFloatingPointBitPattern(fastMathematics::evaluateFastTwoArgumentArcTangent(
             negativeZero, positiveZero)) == extractFloatingPointBitPattern(negativeZero)) &&
        (std::abs(static_cast<double>(fastMathematics::evaluateFastTwoArgumentArcTangent(positiveZero, negativeZero)) -
                  3.14159265358979323846) < 1.0e-6) &&
        (std::abs(static_cast<double>(fastMathematics::evaluateFastTwoArgumentArcTangent(infinity, infinity)) -
                  0.78539816339744830962) < 1.0e-6) &&
        std::isnan(fastMathematics::evaluateFastTwoArgumentArcTangent(quietNotANumber, static_cast<LaneType>(1.0)));

    std::printf("FastMathematics atan2 (%s): maxAbsoluteError=%.3e (limit %.1e) edges=%s\n", precisionLabel,
                maximumAbsoluteError, maximumAllowedFastMathematicsError, edgesValid ? "PASS" : "FAIL");
    return edgesValid && (maximumAbsoluteError < maximumAllowedFastMathematicsError);
}

} // namespace

bool checkFastPowerAndArcTangent() {
    return checkPowerAccuracyAndEdges<float>("float") && checkPowerAccuracyAndEdges<double>("double") &&
           checkArcTangentAccuracyAndEdges<float>("float") && checkArcTangentAccuracyAndEdges<double>("double");
}

} // namespace derivean::engine::test
