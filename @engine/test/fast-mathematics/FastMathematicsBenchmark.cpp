#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/FastMathematicsBenchmark.hpp"

#include "fast-mathematics/fn/FastArcTangent.hpp"
#include "fast-mathematics/fn/FastExponential.hpp"
#include "fast-mathematics/fn/FastLogarithm.hpp"
#include "fast-mathematics/fn/FastPower.hpp"
#include "fast-mathematics/fn/FastSineCosine.hpp"

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {
namespace {

constexpr std::size_t benchmarkElementCount = 16'384U;
constexpr std::size_t benchmarkIterationCount = 64U;

template <class Function> [[nodiscard]] double measureBestNanosecondsPerElement(Function&& kernel) noexcept {
    // Warm up caches and CPU boost frequency before timed passes.
    for (std::size_t warmupIndex = 0U; warmupIndex < 8U; ++warmupIndex) {
        kernel();
    }
    double bestTotalNanoseconds = 1.0e30;
    for (std::size_t passIndex = 0U; passIndex < 5U; ++passIndex) {
        const auto startTime = std::chrono::steady_clock::now();
        for (std::size_t iterationIndex = 0U; iterationIndex < benchmarkIterationCount; ++iterationIndex) {
            kernel();
        }
        const auto endTime = std::chrono::steady_clock::now();
        const double elapsedNanoseconds = std::chrono::duration<double, std::nano>(endTime - startTime).count();
        if (elapsedNanoseconds < bestTotalNanoseconds) {
            bestTotalNanoseconds = elapsedNanoseconds;
        }
    }
    return bestTotalNanoseconds / static_cast<double>(benchmarkElementCount * benchmarkIterationCount);
}

template <class LaneType> [[nodiscard]] bool runPrecisionBenchmark(const char* precisionLabel) {
    std::vector<LaneType> exponentialInputs(benchmarkElementCount);
    std::vector<LaneType> logarithmInputs(benchmarkElementCount);
    std::vector<LaneType> angleInputs(benchmarkElementCount);
    std::vector<LaneType> powerBases(benchmarkElementCount);
    std::vector<LaneType> powerExponents(benchmarkElementCount);
    std::vector<LaneType> arcTangentInputsY(benchmarkElementCount);
    std::vector<LaneType> arcTangentInputsX(benchmarkElementCount);
    std::vector<LaneType> fastOutputs(benchmarkElementCount);
    std::vector<LaneType> fastSecondaryOutputs(benchmarkElementCount);
    std::vector<LaneType> libraryOutputs(benchmarkElementCount);
    std::vector<LaneType> librarySecondaryOutputs(benchmarkElementCount);

    for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
        const double fraction = static_cast<double>(elementIndex) / static_cast<double>(benchmarkElementCount - 1U);
        exponentialInputs[elementIndex] = static_cast<LaneType>(-40.0 + 80.0 * fraction);
        logarithmInputs[elementIndex] = static_cast<LaneType>(0.01 + 1000.0 * fraction);
        angleInputs[elementIndex] = static_cast<LaneType>(-500.0 + 1000.0 * fraction);
        powerBases[elementIndex] = static_cast<LaneType>(0.05 + 15.0 * fraction);
        powerExponents[elementIndex] = static_cast<LaneType>(-3.5 + 7.0 * fraction);
        arcTangentInputsY[elementIndex] = static_cast<LaneType>(-10.0 + 20.0 * fraction);
        arcTangentInputsX[elementIndex] =
            static_cast<LaneType>(((elementIndex & 1U) == 0U ? 1.0 : -1.0) * (0.25 + 9.0 * (1.0 - fraction)));
    }

    volatile double sinkAccumulator = 0.0;
    const auto accumulateOutputs = [&](const std::vector<LaneType>& buffer) noexcept {
        sinkAccumulator =
            sinkAccumulator + static_cast<double>(buffer[0U]) + static_cast<double>(buffer[benchmarkElementCount - 1U]);
    };

    const double fastExponentialNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        fastMathematics::evaluateFastExponentialBatch(exponentialInputs.data(), fastOutputs.data(),
                                                      benchmarkElementCount);
        accumulateOutputs(fastOutputs);
    });
    const double libraryExponentialNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
            libraryOutputs[elementIndex] = std::exp(exponentialInputs[elementIndex]);
        }
        accumulateOutputs(libraryOutputs);
    });

    const double fastLogarithmNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        fastMathematics::evaluateFastNaturalLogarithmBatch(logarithmInputs.data(), fastOutputs.data(),
                                                           benchmarkElementCount);
        accumulateOutputs(fastOutputs);
    });
    const double libraryLogarithmNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
            libraryOutputs[elementIndex] = std::log(logarithmInputs[elementIndex]);
        }
        accumulateOutputs(libraryOutputs);
    });

    const double fastSineCosineNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        fastMathematics::evaluateFastSineCosineBatch(angleInputs.data(), fastOutputs.data(),
                                                     fastSecondaryOutputs.data(), benchmarkElementCount);
        accumulateOutputs(fastOutputs);
        accumulateOutputs(fastSecondaryOutputs);
    });
    const double librarySineCosineNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
            libraryOutputs[elementIndex] = std::sin(angleInputs[elementIndex]);
            librarySecondaryOutputs[elementIndex] = std::cos(angleInputs[elementIndex]);
        }
        accumulateOutputs(libraryOutputs);
        accumulateOutputs(librarySecondaryOutputs);
    });

    const double fastPowerNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        fastMathematics::evaluateFastPowerBatch(powerBases.data(), powerExponents.data(), fastOutputs.data(),
                                                benchmarkElementCount);
        accumulateOutputs(fastOutputs);
    });
    const double libraryPowerNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
            libraryOutputs[elementIndex] = std::pow(powerBases[elementIndex], powerExponents[elementIndex]);
        }
        accumulateOutputs(libraryOutputs);
    });

    const double fastArcTangentNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        fastMathematics::evaluateFastTwoArgumentArcTangentBatch(arcTangentInputsY.data(), arcTangentInputsX.data(),
                                                                fastOutputs.data(), benchmarkElementCount);
        accumulateOutputs(fastOutputs);
    });
    const double libraryArcTangentNanoseconds = measureBestNanosecondsPerElement([&]() noexcept {
        for (std::size_t elementIndex = 0U; elementIndex < benchmarkElementCount; ++elementIndex) {
            libraryOutputs[elementIndex] = std::atan2(arcTangentInputsY[elementIndex], arcTangentInputsX[elementIndex]);
        }
        accumulateOutputs(libraryOutputs);
    });

    const double exponentialSpeedup = libraryExponentialNanoseconds / fastExponentialNanoseconds;
    const double logarithmSpeedup = libraryLogarithmNanoseconds / fastLogarithmNanoseconds;
    const double sineCosineSpeedup = librarySineCosineNanoseconds / fastSineCosineNanoseconds;
    const double powerSpeedup = libraryPowerNanoseconds / fastPowerNanoseconds;
    const double arcTangentSpeedup = libraryArcTangentNanoseconds / fastArcTangentNanoseconds;

    std::printf("FastMathematics benchmark (%s, N=%zu): exp=%.2fns vs %.2fns (%.2fx) | log=%.2fns vs %.2fns (%.2fx) | "
                "sincos=%.2fns vs %.2fns (%.2fx) | pow=%.2fns vs %.2fns (%.2fx) | atan2=%.2fns vs %.2fns (%.2fx)\n",
                precisionLabel, benchmarkElementCount, fastExponentialNanoseconds, libraryExponentialNanoseconds,
                exponentialSpeedup, fastLogarithmNanoseconds, libraryLogarithmNanoseconds, logarithmSpeedup,
                fastSineCosineNanoseconds, librarySineCosineNanoseconds, sineCosineSpeedup, fastPowerNanoseconds,
                libraryPowerNanoseconds, powerSpeedup, fastArcTangentNanoseconds, libraryArcTangentNanoseconds,
                arcTangentSpeedup);

    return std::isfinite(static_cast<double>(sinkAccumulator)) && fastExponentialNanoseconds > 0.0 &&
           fastLogarithmNanoseconds > 0.0 && fastSineCosineNanoseconds > 0.0 && fastPowerNanoseconds > 0.0 &&
           fastArcTangentNanoseconds > 0.0;
}

} // namespace

bool checkFastMathematicsBenchmarkAgainstStandardLibrary() {
    return runPrecisionBenchmark<float>("float") && runPrecisionBenchmark<double>("double");
}

} // namespace derivean::engine::test
