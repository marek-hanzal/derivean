// Pre-#839 branched reference kernels and portable timing harness for exact parity and unpredictable-vs-smooth
// branch-mispredict benchmarking in @engine.
#pragma once

#include "regional-landscape/fn/RegionalDrainageGraph.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::test::branchlessBenchmark {

#if defined(__clang__) || defined(__GNUC__)
#define DERIVEAN_TEST_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define DERIVEAN_TEST_NOINLINE __declspec(noinline)
#else
#define DERIVEAN_TEST_NOINLINE
#endif

template <class KernelCallable>
[[nodiscard]] inline double measureMedianMilliseconds(KernelCallable&& kernel, std::uint32_t sampleCount = 7U) {
    volatile double warmupSink = static_cast<double>(kernel());
    static_cast<void>(warmupSink);
    std::vector<double> elapsedMilliseconds(sampleCount, 0.0);
    for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const auto startTime = std::chrono::steady_clock::now();
        volatile double sinkValue = static_cast<double>(kernel());
        const auto endTime = std::chrono::steady_clock::now();
        static_cast<void>(sinkValue);
        elapsedMilliseconds[sampleIndex] = std::chrono::duration<double, std::milli>(endTime - startTime).count();
    }
    std::sort(elapsedMilliseconds.begin(), elapsedMilliseconds.end());
    return elapsedMilliseconds[sampleCount / 2U];
}

[[nodiscard]] inline std::uint64_t advanceSplitMix64(std::uint64_t& stateInOut) noexcept {
    stateInOut += 0x9E3779B97F4A7C15ULL;
    std::uint64_t mixed = stateInOut;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double nextUnitDouble(std::uint64_t& stateInOut) noexcept {
    return static_cast<double>(advanceSplitMix64(stateInOut) >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] DERIVEAN_TEST_NOINLINE inline float decodeBinary16BranchedReference(std::uint16_t halfBits) noexcept {
    const auto rawBits = static_cast<std::uint32_t>(halfBits);
    const std::uint32_t signBit = (rawBits & 0x8000U) << 16U;
    const std::uint32_t exponentField = (rawBits >> 10U) & 0x1FU;
    const std::uint32_t mantissaField = rawBits & 0x03FFU;
    if (exponentField == 0U) {
        if (mantissaField == 0U) {
            return std::bit_cast<float>(signBit);
        }
        const float normalized = std::ldexp(static_cast<float>(mantissaField), -24);
        return (signBit != 0U) ? -normalized : normalized;
    }
    if (exponentField == 31U) {
        return std::bit_cast<float>(signBit | 0x7F800000U | (mantissaField << 13U));
    }
    return std::bit_cast<float>(signBit | ((exponentField + 112U) << 23U) | (mantissaField << 13U));
}

[[nodiscard]] DERIVEAN_TEST_NOINLINE inline std::uint8_t classifyDominantLithologyBranchedReference(
    double felsicOpticalWeight, double sedimentaryCoverWeight, double sandstoneShare, double shaleShare,
    double carbonateShare, double evaporiteWeight, double volcanicMask, double felsicVolcanicShare,
    double sedimentaryBedResistance, bool prioritizeStratigraphicContrast) noexcept {
    using namespace surfaceExplorer;
    if (evaporiteWeight >= 0.35) {
        return surfaceLithologyFamilyEvaporite;
    }
    if (sedimentaryCoverWeight >= 0.35 && volcanicMask < 0.55) {
        double effectiveCarbonate = carbonateShare;
        double effectiveSandstone = sandstoneShare;
        double effectiveShale = shaleShare;
        if (prioritizeStratigraphicContrast) {
            const double clampedResistance = std::clamp(sedimentaryBedResistance, 0.0, 1.0);
            effectiveCarbonate *= (0.50 + clampedResistance);
            effectiveSandstone *= (0.50 + clampedResistance);
            effectiveShale *= (1.50 - clampedResistance);
        }
        if (effectiveCarbonate >= effectiveSandstone && effectiveCarbonate >= effectiveShale) {
            return surfaceLithologyFamilyLimestoneCarbonate;
        }
        if (effectiveShale > effectiveSandstone) {
            return surfaceLithologyFamilyShaleFine;
        }
        return surfaceLithologyFamilySandstoneSedimentary;
    }
    if (volcanicMask >= 0.45) {
        return felsicVolcanicShare >= 0.50 ? surfaceLithologyFamilyGraniteFelsic : surfaceLithologyFamilyBasaltMafic;
    }
    return felsicOpticalWeight >= 0.40 ? surfaceLithologyFamilyGraniteFelsic : surfaceLithologyFamilyBasaltMafic;
}

[[nodiscard]] DERIVEAN_TEST_NOINLINE inline std::uint8_t selectTopTwoCandidateClassBranchedReference(
    const std::array<std::uint8_t, 12U>& classes, const std::array<double, 12U>& scores, std::uint8_t baselineClass,
    double baselineScore, std::uint8_t& runnerUpClassOut, float& secondaryBlendOut) noexcept {
    std::uint8_t winningClass = baselineClass;
    double winningScore = baselineScore;
    std::uint8_t runnerUpClass = winningClass;
    double runnerUpScore = 0.0;
    for (std::size_t candidateIndex = 0U; candidateIndex < classes.size(); ++candidateIndex) {
        const double score = std::isfinite(scores[candidateIndex]) ? std::max(scores[candidateIndex], 0.0) : 0.0;
        if (score > winningScore) {
            runnerUpClass = winningClass;
            runnerUpScore = winningScore;
            winningClass = classes[candidateIndex];
            winningScore = score;
        } else if (score > runnerUpScore && classes[candidateIndex] != winningClass) {
            runnerUpClass = classes[candidateIndex];
            runnerUpScore = score;
        }
    }
    const double scoreMargin = std::max(winningScore - runnerUpScore, 0.0);
    runnerUpClassOut = runnerUpClass;
    secondaryBlendOut = (runnerUpClass != winningClass && runnerUpScore > 0.35 && scoreMargin < 0.25)
                            ? static_cast<float>(std::clamp(0.45 * (1.0 - scoreMargin / 0.25), 0.0, 0.45))
                            : 0.0f;
    return winningClass;
}

DERIVEAN_TEST_NOINLINE inline void scanEightDirectionReceiversBranchedReference(
    std::uint32_t gridSide, float cardinalSpacing, const std::vector<float>& routedElevation,
    std::vector<std::uint32_t>& receiversOut, std::vector<float>& distancesOut) noexcept {
    const float diagonalSpacing = cardinalSpacing * 1.4142135623730951f;
    const float inverseCardinal = 1.0f / cardinalSpacing;
    const float inverseDiagonal = 1.0f / diagonalSpacing;
    const auto neighborOffsets = regionalLandscape::detail::buildDrainageNeighborOffsets(gridSide);
    for (std::uint32_t rowIndex = 1U; rowIndex + 1U < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 1U; columnIndex + 1U < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const float centerElevation = routedElevation[nodeIndex];
            std::uint32_t bestReceiver = nodeIndex;
            float bestSlope = 0.0f;
            float bestDistance = cardinalSpacing;
            const std::uint32_t directionStart = (nodeIndex * 3U) & 7U;
            for (std::uint32_t directionOffset = 0U; directionOffset < 8U; ++directionOffset) {
                const std::uint32_t directionIndex = (directionStart + directionOffset) & 7U;
                const auto neighborIndex =
                    static_cast<std::uint32_t>(static_cast<std::int32_t>(nodeIndex) + neighborOffsets[directionIndex]);
                const float dropMeters = centerElevation - routedElevation[neighborIndex];
                if (!(dropMeters > 0.0f)) {
                    continue;
                }
                const float slope = dropMeters * (regionalLandscape::detail::drainageIsDiagonalDirection[directionIndex]
                                                      ? inverseDiagonal
                                                      : inverseCardinal);
                if (slope > bestSlope) {
                    bestSlope = slope;
                    bestReceiver = neighborIndex;
                    bestDistance = regionalLandscape::detail::drainageIsDiagonalDirection[directionIndex]
                                       ? diagonalSpacing
                                       : cardinalSpacing;
                }
            }
            receiversOut[nodeIndex] = bestReceiver;
            distancesOut[nodeIndex] = bestDistance;
        }
    }
}

[[nodiscard]] DERIVEAN_TEST_NOINLINE inline double evaluateWorleyEdgeBranchedReference(
    const core::Vector3Double& positionMeters, double cellScaleMeters, std::uint64_t planetSeed) noexcept {
    using namespace terrainArchetypes::detail;
    const ScaledLatticeCellCoordinates cell = computeScaledLatticeCellCoordinates(positionMeters, cellScaleMeters);
    double nearestSquared = std::numeric_limits<double>::infinity();
    double secondNearestSquared = std::numeric_limits<double>::infinity();
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash = hashLatticeCoordinates(
                    cell.baseCellX + offsetX, cell.baseCellY + offsetY, cell.baseCellZ + offsetZ, planetSeed);
                const std::uint64_t hashY = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashZ = mixSplitMix64Bits(hashY ^ 0x2545F4914F6CDD1DULL);
                const double deltaX =
                    static_cast<double>(offsetX) + 0.15 + 0.70 * convertBitsToUnitDouble(cellHash) - cell.fractionX;
                const double deltaY =
                    static_cast<double>(offsetY) + 0.15 + 0.70 * convertBitsToUnitDouble(hashY) - cell.fractionY;
                const double deltaZ =
                    static_cast<double>(offsetZ) + 0.15 + 0.70 * convertBitsToUnitDouble(hashZ) - cell.fractionZ;
                const double squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                if (squaredDistance < nearestSquared) {
                    secondNearestSquared = nearestSquared;
                    nearestSquared = squaredDistance;
                } else if (squaredDistance < secondNearestSquared) {
                    secondNearestSquared = squaredDistance;
                }
            }
        }
    }
    return std::clamp(std::sqrt(secondNearestSquared) - std::sqrt(nearestSquared), 0.0, 1.0);
}

} // namespace derivean::engine::test::branchlessBenchmark
