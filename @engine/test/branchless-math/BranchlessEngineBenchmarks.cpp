// Exact bit-parity and before/after throughput benchmarks for @engine branchless math refactors across BOTH
// unpredictable mixed-cell inputs (~50% branch mispredict rate) and smooth spatially coherent planetary fields.
#include "branchless-math/BranchlessEngineParityHelpers.hpp"

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] bool verifyAndBenchmarkGeochemicalTopTwo();
[[nodiscard]] bool verifyAndBenchmarkWorleyDrainageAndSurfaceNets();

namespace {

using namespace branchlessBenchmark;

struct LithologySampleInput {
    double felsicOpticalWeight = 0.0;
    double sedimentaryCoverWeight = 0.0;
    double sandstoneShare = 0.0;
    double shaleShare = 0.0;
    double carbonateShare = 0.0;
    double evaporiteWeight = 0.0;
    double volcanicMask = 0.0;
    double felsicVolcanicShare = 0.0;
    double sedimentaryBedResistance = 0.0;
    bool prioritizeStratigraphicContrast = false;
};

[[nodiscard]] bool verifyAndBenchmarkBinary16Decode() {
    constexpr std::size_t sampleCount = surfaceExplorer::localCollisionFieldTotalSampleCount;
    std::vector<std::uint16_t> mixedHalfSamples(sampleCount);
    std::vector<std::uint16_t> smoothHalfSamples(sampleCount);
    std::uint64_t randomState = 0xB16B00B5839ULL;
    for (std::size_t index = 0U; index < sampleCount; ++index) {
        const std::uint64_t selector = advanceSplitMix64(randomState);
        const auto bucket = static_cast<std::uint32_t>(selector & 3U);
        if (bucket == 0U) {
            mixedHalfSamples[index] = static_cast<std::uint16_t>((selector >> 8U) & 0x83FFU);
        } else if (bucket == 1U) {
            mixedHalfSamples[index] = static_cast<std::uint16_t>(((selector >> 8U) & 0x8000U) | 0x7C00U);
        } else {
            const float signedDistance = static_cast<float>(nextUnitDouble(randomState) * 20.0 - 10.0);
            mixedHalfSamples[index] = surfaceExplorer::encodeFloatToBinary16(signedDistance);
        }
        const float smoothDistance = static_cast<float>(static_cast<double>(index % 64U) * 0.5 - 16.0 +
                                                        0.1 * std::sin(static_cast<double>(index) * 0.01));
        smoothHalfSamples[index] = surfaceExplorer::encodeFloatToBinary16(smoothDistance);
    }

    std::vector<float> referenceOutput(sampleCount);
    std::vector<float> branchlessOutput(sampleCount);
    for (std::size_t index = 0U; index < sampleCount; ++index) {
        referenceOutput[index] = decodeBinary16BranchedReference(mixedHalfSamples[index]);
        branchlessOutput[index] = surfaceExplorer::decodeBinary16ToFloat(mixedHalfSamples[index]);
        if (std::bit_cast<std::uint32_t>(referenceOutput[index]) !=
            std::bit_cast<std::uint32_t>(branchlessOutput[index])) {
            std::fprintf(stderr, "[FAIL] BranchlessEngine: binary16 parity mismatch at index=%zu\n", index);
            return false;
        }
    }

    constexpr std::uint32_t passes = 8U;
    const auto runDecode = [&](const std::vector<std::uint16_t>& source, bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            double checksum = 0.0;
            for (std::uint32_t passIndex = 0U; passIndex < passes; ++passIndex) {
                if (useBranchless) {
                    for (std::size_t index = 0U; index < sampleCount; ++index) {
                        branchlessOutput[index] = surfaceExplorer::decodeBinary16ToFloat(source[index]);
                    }
                    checksum += static_cast<double>(branchlessOutput[passIndex]);
                } else {
                    for (std::size_t index = 0U; index < sampleCount; ++index) {
                        referenceOutput[index] = decodeBinary16BranchedReference(source[index]);
                    }
                    checksum += static_cast<double>(referenceOutput[passIndex]);
                }
            }
            return checksum;
        });
    };

    const double mixedBranchedMilliseconds = runDecode(mixedHalfSamples, false);
    const double mixedBranchlessMilliseconds = runDecode(mixedHalfSamples, true);
    const double smoothBranchedMilliseconds = runDecode(smoothHalfSamples, false);
    const double smoothBranchlessMilliseconds = runDecode(smoothHalfSamples, true);
    std::printf("  [Engine Bench 1] decodeBinary16 (147,456 x %u): mixed %.3f -> %.3f ms (%.2fx) | smooth %.3f -> %.3f "
                "ms (%.2fx) | bitExact=PASS\n",
                passes, mixedBranchedMilliseconds, mixedBranchlessMilliseconds,
                mixedBranchedMilliseconds / std::max(mixedBranchlessMilliseconds, 1.0e-6), smoothBranchedMilliseconds,
                smoothBranchlessMilliseconds,
                smoothBranchedMilliseconds / std::max(smoothBranchlessMilliseconds, 1.0e-6));
    return true;
}

[[nodiscard]] bool verifyAndBenchmarkLithologyClassifier() {
    constexpr std::size_t cellCount = 65'536U;
    std::vector<LithologySampleInput> mixedInputs(cellCount);
    std::vector<LithologySampleInput> smoothInputs(cellCount);
    std::uint64_t randomState = 0x11740106839ULL;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        mixedInputs[index] = LithologySampleInput{
            .felsicOpticalWeight = nextUnitDouble(randomState),
            .sedimentaryCoverWeight = nextUnitDouble(randomState),
            .sandstoneShare = nextUnitDouble(randomState),
            .shaleShare = nextUnitDouble(randomState),
            .carbonateShare = nextUnitDouble(randomState),
            .evaporiteWeight = nextUnitDouble(randomState) * 0.70,
            .volcanicMask = nextUnitDouble(randomState),
            .felsicVolcanicShare = nextUnitDouble(randomState),
            .sedimentaryBedResistance = nextUnitDouble(randomState),
            .prioritizeStratigraphicContrast = (advanceSplitMix64(randomState) & 1ULL) != 0ULL,
        };
        const double smoothPhase = static_cast<double>(index) / static_cast<double>(cellCount);
        smoothInputs[index] = LithologySampleInput{
            .felsicOpticalWeight = 0.5 + 0.45 * std::sin(smoothPhase * 6.283185307179586),
            .sedimentaryCoverWeight = 0.5 + 0.45 * std::cos(smoothPhase * 3.141592653589793),
            .sandstoneShare = 0.35 + 0.25 * std::sin(smoothPhase * 9.42477796076938),
            .shaleShare = 0.35 + 0.25 * std::cos(smoothPhase * 9.42477796076938),
            .carbonateShare = 0.30,
            .evaporiteWeight = smoothPhase > 0.85 ? 0.50 : 0.05,
            .volcanicMask = smoothPhase < 0.20 ? 0.65 : 0.10,
            .felsicVolcanicShare = 0.55,
            .sedimentaryBedResistance = 0.5 + 0.4 * std::sin(smoothPhase * 12.566370614359172),
            .prioritizeStratigraphicContrast = smoothPhase > 0.5,
        };
    }

    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& sample = mixedInputs[index];
        const std::uint8_t expectedFamily = classifyDominantLithologyBranchedReference(
            sample.felsicOpticalWeight, sample.sedimentaryCoverWeight, sample.sandstoneShare, sample.shaleShare,
            sample.carbonateShare, sample.evaporiteWeight, sample.volcanicMask, sample.felsicVolcanicShare,
            sample.sedimentaryBedResistance, sample.prioritizeStratigraphicContrast);
        const std::uint8_t actualFamily = surfaceExplorer::detail::classifyDominantLithologyFamily(
            sample.felsicOpticalWeight, sample.sedimentaryCoverWeight, sample.sandstoneShare, sample.shaleShare,
            sample.carbonateShare, sample.evaporiteWeight, sample.volcanicMask, sample.felsicVolcanicShare,
            sample.sedimentaryBedResistance, sample.prioritizeStratigraphicContrast);
        if (expectedFamily != actualFamily) {
            std::fprintf(stderr, "[FAIL] BranchlessEngine: lithology parity mismatch at index=%zu\n", index);
            return false;
        }
    }

    constexpr std::uint32_t passes = 8U;
    const auto runLithology = [&](const std::vector<LithologySampleInput>& inputs, bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            std::uint64_t accumulator = 0ULL;
            for (std::uint32_t passIndex = 0U; passIndex < passes; ++passIndex) {
                for (const auto& sample : inputs) {
                    accumulator += useBranchless
                                       ? surfaceExplorer::detail::classifyDominantLithologyFamily(
                                             sample.felsicOpticalWeight, sample.sedimentaryCoverWeight,
                                             sample.sandstoneShare, sample.shaleShare, sample.carbonateShare,
                                             sample.evaporiteWeight, sample.volcanicMask, sample.felsicVolcanicShare,
                                             sample.sedimentaryBedResistance, sample.prioritizeStratigraphicContrast)
                                       : classifyDominantLithologyBranchedReference(
                                             sample.felsicOpticalWeight, sample.sedimentaryCoverWeight,
                                             sample.sandstoneShare, sample.shaleShare, sample.carbonateShare,
                                             sample.evaporiteWeight, sample.volcanicMask, sample.felsicVolcanicShare,
                                             sample.sedimentaryBedResistance, sample.prioritizeStratigraphicContrast);
                }
            }
            return static_cast<double>(accumulator);
        });
    };

    const double mixedBranchedMilliseconds = runLithology(mixedInputs, false);
    const double mixedBranchlessMilliseconds = runLithology(mixedInputs, true);
    const double smoothBranchedMilliseconds = runLithology(smoothInputs, false);
    const double smoothBranchlessMilliseconds = runLithology(smoothInputs, true);
    std::printf("  [Engine Bench 2] classifyDominantLithology (65,536 x %u): mixed %.3f -> %.3f ms (%.2fx) | smooth "
                "%.3f -> %.3f ms (%.2fx) | bitExact=PASS\n",
                passes, mixedBranchedMilliseconds, mixedBranchlessMilliseconds,
                mixedBranchedMilliseconds / std::max(mixedBranchlessMilliseconds, 1.0e-6), smoothBranchedMilliseconds,
                smoothBranchlessMilliseconds,
                smoothBranchedMilliseconds / std::max(smoothBranchlessMilliseconds, 1.0e-6));
    return true;
}

} // namespace

bool checkBranchlessEngineParityAndBenchmarks() {
    return verifyAndBenchmarkBinary16Decode() && verifyAndBenchmarkLithologyClassifier() &&
           verifyAndBenchmarkGeochemicalTopTwo() && verifyAndBenchmarkWorleyDrainageAndSurfaceNets();
}

} // namespace derivean::engine::test
