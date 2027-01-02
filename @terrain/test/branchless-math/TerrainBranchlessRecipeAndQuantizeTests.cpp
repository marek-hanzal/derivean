// Bit-exact parity and unpredictable-vs-smooth throughput benchmarks for @terrain top-2 land archetype recipe
// resolution and quantized fallback column stratigraphy packing.
#include "branchless-math/TerrainBranchlessHelpers.hpp"
#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/ResolveClipmapGeologicalStackRecipe.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] DERIVEAN_TERRAIN_TEST_NOINLINE engine::terrainArchetypes::ArchetypeIdentifier
selectTopTwoLandArchetypeBranchedReference(const engine::terrainArchetypes::RegionalArchetypeWeights& regionalWeights,
                                           engine::terrainArchetypes::ArchetypeIdentifier& secondOut,
                                           double& totalLandOut) noexcept {
    using namespace engine::terrainArchetypes;
    double totalLandWeight = 0.0;
    ArchetypeIdentifier firstIdentifier = ArchetypeIdentifier::Fallback;
    double firstWeight = 0.0;
    ArchetypeIdentifier secondIdentifier = ArchetypeIdentifier::Fallback;
    double secondWeight = 0.0;
    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
        if (!composition.isLandVolumeStackArchetype) {
            continue;
        }
        const float rawWeight = regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
        if (!std::isfinite(rawWeight) || !(rawWeight > 1.0e-5f)) {
            continue;
        }
        const double candidateWeight = static_cast<double>(rawWeight);
        totalLandWeight += candidateWeight;
        if (candidateWeight > firstWeight) {
            secondIdentifier = firstIdentifier;
            secondWeight = firstWeight;
            firstIdentifier = composition.identifier;
            firstWeight = candidateWeight;
        } else if (candidateWeight > secondWeight) {
            secondIdentifier = composition.identifier;
            secondWeight = candidateWeight;
        }
    }
    secondOut = secondIdentifier;
    totalLandOut = totalLandWeight;
    return firstIdentifier;
}

} // namespace

bool verifyAndBenchmarkRecipeTopTwoAndQuantizedStratigraphy() {
    engine::terrainArchetypes::WorldArchetypeContext sampleContext{};
    sampleContext.surfaceTemperatureKelvin = 290.0;
    sampleContext.elevationMeters = 450.0;
    constexpr std::size_t recipeWeightCount = 16'384U;
    std::vector<engine::terrainArchetypes::RegionalArchetypeWeights> mixedWeights(recipeWeightCount);
    std::vector<engine::terrainArchetypes::RegionalArchetypeWeights> smoothWeights(recipeWeightCount);
    std::uint64_t randomState = 0xAE01CE839ULL;
    for (std::size_t index = 0U; index < recipeWeightCount; ++index) {
        mixedWeights[index].isFallback = false;
        smoothWeights[index].isFallback = false;
        for (std::size_t slot = 0U; slot < mixedWeights[index].weights.size(); ++slot) {
            mixedWeights[index].weights[slot] = branchlessHelpers::nextUnitFloat(randomState);
            smoothWeights[index].weights[slot] = (slot == 3U) ? 0.80f : ((slot == 4U) ? 0.20f : 0.0f);
        }
    }
    for (std::size_t index = 0U; index < 2048U; ++index) {
        engine::terrainArchetypes::ArchetypeIdentifier expectedSecond =
            engine::terrainArchetypes::ArchetypeIdentifier::Fallback;
        double expectedTotalLand = 0.0;
        const auto expectedFirst =
            selectTopTwoLandArchetypeBranchedReference(mixedWeights[index], expectedSecond, expectedTotalLand);
        const auto resolved =
            sparseSdf::detail::resolveClipmapGeologicalStackRecipe(expectedFirst, sampleContext, mixedWeights[index]);
        const float expectedActiveWeight = static_cast<float>(std::clamp(expectedTotalLand, 0.0, 1.0));
        if (!resolved.active ||
            std::bit_cast<std::uint32_t>(resolved.activeWeight) != std::bit_cast<std::uint32_t>(expectedActiveWeight)) {
            std::fprintf(stderr, "[FAIL] TerrainBranchless: resolveClipmapGeologicalStackRecipe parity mismatch\n");
            return false;
        }
    }

    const auto runTopTwoLand = [&](const std::vector<engine::terrainArchetypes::RegionalArchetypeWeights>& items,
                                   bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            double checksum = 0.0;
            for (const auto& regionalWeights : items) {
                if (useBranchless) {
                    using namespace engine::terrainArchetypes;
                    double totalLandWeight = 0.0;
                    std::uint8_t firstByte = static_cast<std::uint8_t>(ArchetypeIdentifier::Fallback);
                    double firstWeight = 0.0;
                    std::uint8_t secondByte = static_cast<std::uint8_t>(ArchetypeIdentifier::Fallback);
                    double secondWeight = 0.0;
                    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
                        if (!composition.isLandVolumeStackArchetype) {
                            continue;
                        }
                        const float rawWeight =
                            regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
                        const bool active =
                            engine::branchlessMath::isFiniteFloatBranchless(rawWeight) & (rawWeight > 1.0e-5f);
                        const double weight =
                            engine::branchlessMath::selectBranchlessDouble(active, static_cast<double>(rawWeight), 0.0);
                        totalLandWeight += weight;
                        engine::branchlessMath::updateTopTwoCandidatesBranchlessUint8Double(
                            static_cast<std::uint8_t>(composition.identifier), weight, firstByte, firstWeight,
                            secondByte, secondWeight);
                    }
                    checksum += static_cast<double>(firstByte + secondByte) + totalLandWeight;
                } else {
                    engine::terrainArchetypes::ArchetypeIdentifier secondIdentifier =
                        engine::terrainArchetypes::ArchetypeIdentifier::Fallback;
                    double totalLandWeight = 0.0;
                    const auto firstIdentifier =
                        selectTopTwoLandArchetypeBranchedReference(regionalWeights, secondIdentifier, totalLandWeight);
                    checksum += static_cast<double>(static_cast<std::uint8_t>(firstIdentifier) +
                                                    static_cast<std::uint8_t>(secondIdentifier)) +
                                totalLandWeight;
                }
            }
            return checksum;
        });
    };
    const double recipeMixedBeforeMilliseconds = runTopTwoLand(mixedWeights, false);
    const double recipeMixedAfterMilliseconds = runTopTwoLand(mixedWeights, true);
    const double recipeSmoothBeforeMilliseconds = runTopTwoLand(smoothWeights, false);
    const double recipeSmoothAfterMilliseconds = runTopTwoLand(smoothWeights, true);
    std::printf("  [Terrain Bench 3] Recipe top-2 land archetype (16,384 cells): mixed %.3f -> %.3f ms (%.2fx) | "
                "smooth %.3f -> %.3f ms (%.2fx) | bitExact=PASS\n",
                recipeMixedBeforeMilliseconds, recipeMixedAfterMilliseconds,
                recipeMixedBeforeMilliseconds / std::max(recipeMixedAfterMilliseconds, 1.0e-6),
                recipeSmoothBeforeMilliseconds, recipeSmoothAfterMilliseconds,
                recipeSmoothBeforeMilliseconds / std::max(recipeSmoothAfterMilliseconds, 1.0e-6));

    engine::terrainArchetypes::SharedColumnHorizonProfile profile{};
    profile.horizonCount = 4U;
    const std::array<double, 4U> thicknesses{5.2, 42.3, 212.0, 810.0};
    const std::array<float, 4U> expectedQuantized{5.0f, 40.0f, 200.0f, 750.0f};
    for (std::uint32_t horizonIndex = 0U; horizonIndex < 4U; ++horizonIndex) {
        profile.horizons[horizonIndex].thicknessMeters = thicknesses[horizonIndex];
        profile.horizons[horizonIndex].linearAlbedoRgb = {0.25f, 0.0f, 0.001f};
        profile.horizons[horizonIndex].roughness = 0.5f;
    }
    const auto packed = sparseSdf::packQuantizedFallbackGpuColumnStratigraphyRecord(profile);
    for (std::uint32_t horizonIndex = 0U; horizonIndex < 4U; ++horizonIndex) {
        if (packed.horizons[horizonIndex].depthThicknessHardnessBrittleness.y != expectedQuantized[horizonIndex] ||
            packed.horizons[horizonIndex].linearAlbedoGreen != 0.0f ||
            packed.horizons[horizonIndex].linearAlbedoBlue != 0.008f) {
            std::fprintf(stderr, "[FAIL] TerrainBranchless: quantized stratigraphy parity mismatch at horizon=%u\n",
                         horizonIndex);
            return false;
        }
    }
    return true;
}

} // namespace derivean::terrain::test
