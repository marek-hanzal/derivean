// Exact bit-parity and unpredictable-vs-smooth throughput benchmark for geochemical top-2 candidate selection.
#include "branchless-math/BranchlessEngineParityHelpers.hpp"

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

bool verifyAndBenchmarkGeochemicalTopTwo() {
    using namespace branchlessBenchmark;
    constexpr std::size_t scoreRows = 32'768U;
    constexpr std::array<std::uint8_t, 12U> candidateClasses{10U, 11U, 12U, 13U, 14U, 15U,
                                                             16U, 17U, 18U, 19U, 20U, 21U};
    std::vector<std::array<double, 12U>> mixedScores(scoreRows);
    std::vector<std::array<double, 12U>> smoothScores(scoreRows);
    std::uint64_t randomState = 0x5C0AE839ULL;
    for (std::size_t rowIndex = 0U; rowIndex < scoreRows; ++rowIndex) {
        const double phase = static_cast<double>(rowIndex) * 0.001;
        for (std::size_t slot = 0U; slot < 12U; ++slot) {
            mixedScores[rowIndex][slot] = nextUnitDouble(randomState);
            smoothScores[rowIndex][slot] = 0.5 + 0.45 * std::sin(phase + static_cast<double>(slot) * 0.5);
        }
    }
    for (std::size_t rowIndex = 0U; rowIndex < scoreRows; ++rowIndex) {
        std::uint8_t expectedRunnerUp = 0U;
        float expectedBlend = 0.0f;
        const std::uint8_t expectedWinner = selectTopTwoCandidateClassBranchedReference(
            candidateClasses, mixedScores[rowIndex], 1U, 0.56, expectedRunnerUp, expectedBlend);
        std::uint8_t actualWinner = 1U;
        double actualWinnerScore = 0.56;
        std::uint8_t actualRunnerUp = 1U;
        double actualRunnerUpScore = 0.0;
        for (std::size_t slot = 0U; slot < 12U; ++slot) {
            const double sanitized = branchlessMath::sanitizeNonNegativeBranchlessDouble(mixedScores[rowIndex][slot]);
            branchlessMath::updateTopTwoCandidatesBranchlessUint8Double(candidateClasses[slot], sanitized, actualWinner,
                                                                        actualWinnerScore, actualRunnerUp,
                                                                        actualRunnerUpScore);
        }
        const double margin = branchlessMath::maximumBranchlessDouble(actualWinnerScore - actualRunnerUpScore, 0.0);
        const float actualBlend = branchlessMath::selectBranchlessFloat(
            branchlessMath::allConditionsBranchless(actualRunnerUp != actualWinner, actualRunnerUpScore > 0.35,
                                                    margin < 0.25),
            static_cast<float>(branchlessMath::clampBranchlessDouble(0.45 * (1.0 - margin / 0.25), 0.0, 0.45)), 0.0f);
        if (expectedWinner != actualWinner || expectedRunnerUp != actualRunnerUp ||
            std::bit_cast<std::uint32_t>(expectedBlend) != std::bit_cast<std::uint32_t>(actualBlend)) {
            std::fprintf(stderr, "[FAIL] BranchlessEngine: top-2 candidate parity mismatch at row=%zu\n", rowIndex);
            return false;
        }
    }

    const auto runTopTwo = [&](const std::vector<std::array<double, 12U>>& rows, bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            double checksum = 0.0;
            for (const auto& scores : rows) {
                if (useBranchless) {
                    std::uint8_t winningClass = 1U;
                    double winningScore = 0.56;
                    std::uint8_t runnerUpClass = 1U;
                    double runnerUpScore = 0.0;
                    for (std::size_t slot = 0U; slot < 12U; ++slot) {
                        const double sanitized = branchlessMath::sanitizeNonNegativeBranchlessDouble(scores[slot]);
                        branchlessMath::updateTopTwoCandidatesBranchlessUint8Double(candidateClasses[slot], sanitized,
                                                                                    winningClass, winningScore,
                                                                                    runnerUpClass, runnerUpScore);
                    }
                    checksum += static_cast<double>(winningClass + runnerUpClass) + winningScore;
                } else {
                    std::uint8_t runnerUpClass = 0U;
                    float blend = 0.0f;
                    const std::uint8_t winner = selectTopTwoCandidateClassBranchedReference(
                        candidateClasses, scores, 1U, 0.56, runnerUpClass, blend);
                    checksum += static_cast<double>(winner + runnerUpClass) + static_cast<double>(blend);
                }
            }
            return checksum;
        });
    };
    const double topTwoMixedBeforeMilliseconds = runTopTwo(mixedScores, false);
    const double topTwoMixedAfterMilliseconds = runTopTwo(mixedScores, true);
    const double topTwoSmoothBeforeMilliseconds = runTopTwo(smoothScores, false);
    const double topTwoSmoothAfterMilliseconds = runTopTwo(smoothScores, true);
    std::printf("  [Engine Bench 3] Geochemical top-2 (32,768 x 12): mixed %.3f -> %.3f ms (%.2fx) | smooth %.3f -> "
                "%.3f ms (%.2fx) | bitExact=PASS\n",
                topTwoMixedBeforeMilliseconds, topTwoMixedAfterMilliseconds,
                topTwoMixedBeforeMilliseconds / std::max(topTwoMixedAfterMilliseconds, 1.0e-6),
                topTwoSmoothBeforeMilliseconds, topTwoSmoothAfterMilliseconds,
                topTwoSmoothBeforeMilliseconds / std::max(topTwoSmoothAfterMilliseconds, 1.0e-6));
    return true;
}

} // namespace derivean::engine::test
