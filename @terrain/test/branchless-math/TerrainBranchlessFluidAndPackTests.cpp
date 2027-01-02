// Bit-exact parity and before/after unpredictable-vs-smooth throughput benchmarks for @terrain unorm8 fluid packing
// and clipmap fluid columnFlags assembly.
#include "branchless-math/TerrainBranchlessHelpers.hpp"
#include "branchless-math/TerrainBranchlessMathTests.hpp"
#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"

#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "sparse-sdf/fn/ResolveColumnContextFluidState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {

[[nodiscard]] bool verifyAndBenchmarkRecipeTopTwoAndQuantizedStratigraphy();

namespace {

[[nodiscard]] DERIVEAN_TERRAIN_TEST_NOINLINE std::uint32_t packUnorm8x4BranchedReference(float channel0, float channel1,
                                                                                         float channel2,
                                                                                         float channel3) noexcept {
    const auto quantize = [](float value) noexcept -> std::uint32_t {
        return static_cast<std::uint32_t>(std::lround(std::clamp(value, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
    };
    return quantize(channel0) | (quantize(channel1) << 8U) | (quantize(channel2) << 16U) | (quantize(channel3) << 24U);
}

[[nodiscard]] DERIVEAN_TERRAIN_TEST_NOINLINE std::uint32_t assembleColumnFlagsBranchedReference(
    bool hasWater, bool hasNearbyWaterSurface, bool isMolten, bool hasConsolidatedSeaIce, bool hasLiveDepositedOverride,
    bool emitActiveFluidSurface, bool isOpaqueMeltFluid, bool isOpaqueFluid, bool isTerrestrialFluid) noexcept {
    std::uint32_t columnFlags = 0U;
    if (hasWater || hasNearbyWaterSurface || (emitActiveFluidSurface && !isOpaqueMeltFluid)) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagHasWater;
    }
    if (isMolten) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagMoltenPlate;
    }
    if (hasConsolidatedSeaIce) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagConsolidatedSeaIce;
    }
    if (hasLiveDepositedOverride) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagLiveDepositedOverride;
    }
    if (emitActiveFluidSurface) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagHasActiveFluidSurface;
    }
    if (isOpaqueFluid) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagIsOpaqueFluid;
    }
    if (isTerrestrialFluid) {
        columnFlags |= sparseSdf::sparseSdfColumnFlagIsTerrestrialFluid;
    }
    return columnFlags & sparseSdf::sparseSdfColumnFlagsBitMask;
}

[[nodiscard]] bool verifyAndBenchmarkPackUnorm8x4() {
    constexpr std::size_t cellCount = 65'536U;
    std::vector<std::array<float, 4U>> mixedInputs(cellCount);
    std::vector<std::array<float, 4U>> smoothInputs(cellCount);
    std::uint64_t randomState = 0x7E44A1839ULL;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        mixedInputs[index] = {branchlessHelpers::nextUnitFloat(randomState) * 1.4f - 0.2f,
                              branchlessHelpers::nextUnitFloat(randomState) * 1.4f - 0.2f,
                              branchlessHelpers::nextUnitFloat(randomState) * 1.4f - 0.2f,
                              branchlessHelpers::nextUnitFloat(randomState) * 1.4f - 0.2f};
        const float smoothPhase = static_cast<float>(index) / static_cast<float>(cellCount);
        smoothInputs[index] = {smoothPhase, 1.0f - smoothPhase, 0.5f * smoothPhase, 0.25f + 0.5f * smoothPhase};
    }

    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& channels = mixedInputs[index];
        const std::uint32_t expected =
            packUnorm8x4BranchedReference(channels[0U], channels[1U], channels[2U], channels[3U]);
        const std::uint32_t actual =
            sparseSdf::detail::packUnorm8x4FluidChannels(channels[0U], channels[1U], channels[2U], channels[3U]);
        if (expected != actual) {
            std::fprintf(stderr, "[FAIL] TerrainBranchless: packUnorm8x4 parity mismatch at index=%zu\n", index);
            return false;
        }
    }

    constexpr std::uint32_t passes = 8U;
    const auto runPack = [&](const std::vector<std::array<float, 4U>>& inputs, bool useBranchless) {
        return measureMedianMilliseconds([&]() {
            std::uint64_t sum = 0ULL;
            for (std::uint32_t passIndex = 0U; passIndex < passes; ++passIndex) {
                for (const auto& channels : inputs) {
                    sum += useBranchless
                               ? sparseSdf::detail::packUnorm8x4FluidChannels(channels[0U], channels[1U], channels[2U],
                                                                              channels[3U])
                               : packUnorm8x4BranchedReference(channels[0U], channels[1U], channels[2U], channels[3U]);
                }
            }
            return sum;
        });
    };

    const double mixedBeforeMilliseconds = runPack(mixedInputs, false);
    const double mixedAfterMilliseconds = runPack(mixedInputs, true);
    const double smoothBeforeMilliseconds = runPack(smoothInputs, false);
    const double smoothAfterMilliseconds = runPack(smoothInputs, true);
    std::printf("  [Terrain Bench 1] packUnorm8x4FluidChannels (65,536 x %u): mixed %.3f -> %.3f ms (%.2fx) | smooth "
                "%.3f -> %.3f ms (%.2fx) | bitExact=PASS\n",
                passes, mixedBeforeMilliseconds, mixedAfterMilliseconds,
                mixedBeforeMilliseconds / std::max(mixedAfterMilliseconds, 1.0e-6), smoothBeforeMilliseconds,
                smoothAfterMilliseconds, smoothBeforeMilliseconds / std::max(smoothAfterMilliseconds, 1.0e-6));
    return true;
}

[[nodiscard]] bool verifyAndBenchmarkFluidFlags() {
    struct FluidFlagCase {
        engine::terrainArchetypes::WorldArchetypeContext context{};
        engine::terrainArchetypes::PreparedGeologicalColumnStack stack{};
        engine::terrainArchetypes::ArchetypeFluidSample fluid{};
        double solidBedMeters = 0.0;
        bool isMolten = false;
    };

    constexpr std::size_t caseCount = 32'768U;
    std::vector<FluidFlagCase> mixedCases(caseCount);
    std::vector<FluidFlagCase> smoothCases(caseCount);
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    std::uint64_t randomState = 0xF101D839ULL;
    for (std::size_t index = 0U; index < caseCount; ++index) {
        const std::uint64_t bits = branchlessHelpers::advanceSplitMix64(randomState);
        FluidFlagCase mixed{};
        mixed.context.hasWater = (bits & 1ULL) != 0ULL;
        mixed.context.hasNearbyWaterSurface = (bits & 2ULL) != 0ULL;
        mixed.context.hasLiveDepositedMaterialOverride = (bits & 4ULL) != 0ULL;
        mixed.context.waterDepthMeters =
            mixed.context.hasWater ? (branchlessHelpers::nextUnitFloat(randomState) * 50.0) : 0.0;
        mixed.context.surfaceIceFraction = branchlessHelpers::nextUnitFloat(randomState);
        mixed.context.waterSurfaceReferenceElevationMeters = 10.0;
        mixed.stack.surfaceTemperatureKelvin = 290.0f;
        mixed.fluid.hasFluid = (bits & 8ULL) != 0ULL;
        mixed.fluid.fluidMeltFraction = (bits & 16ULL) != 0ULL ? 0.4f : 0.0f;
        mixed.fluid.surfaceIceCoverFraction = branchlessHelpers::nextUnitFloat(randomState);
        mixed.fluid.fluidSurfaceElevationMeters = 12.0;
        mixed.fluid.fluidDepthMeters = 2.0;
        mixed.fluid.fluidTemperatureKelvin = 300.0f;
        mixed.solidBedMeters = 5.0;
        mixed.isMolten = (bits & 32ULL) != 0ULL;
        mixedCases[index] = mixed;

        FluidFlagCase smooth = mixed;
        smooth.context.hasWater = index < (caseCount / 2U);
        smooth.context.hasNearbyWaterSurface = smooth.context.hasWater;
        smooth.context.hasLiveDepositedMaterialOverride = false;
        smooth.fluid.hasFluid = smooth.context.hasWater;
        smooth.fluid.fluidMeltFraction = 0.0f;
        smooth.isMolten = false;
        smoothCases[index] = smooth;
    }

    for (std::size_t index = 0U; index < caseCount; ++index) {
        const FluidFlagCase& item = mixedCases[index];
        const auto resolved = sparseSdf::detail::resolveColumnContextFluidState(
            explorer, item.context, item.stack, item.fluid, item.solidBedMeters, item.isMolten);
        const bool isOpaqueMelt = item.fluid.fluidMeltFraction > sparseSdf::detail::opaqueMeltFractionThreshold;
        const bool hasConsolidatedIce =
            !isOpaqueMelt && item.context.hasWater &&
            std::max(item.fluid.surfaceIceCoverFraction, static_cast<float>(item.context.surfaceIceFraction)) >=
                engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold;
        const bool emitFluid = item.fluid.hasFluid && !item.isMolten && !isOpaqueMelt;
        const bool isOpaqueFluid = emitFluid && hasConsolidatedIce;
        const bool isTerrestrial =
            !isOpaqueMelt && !item.context.hasWater &&
            (emitFluid || (item.fluid.opticalAbsorptionRgb.r + item.fluid.opticalAbsorptionRgb.g +
                           item.fluid.opticalAbsorptionRgb.b) > 1.0e-5f);
        const std::uint32_t expectedFlags = assembleColumnFlagsBranchedReference(
            item.context.hasWater, item.context.hasNearbyWaterSurface, item.isMolten, hasConsolidatedIce,
            item.context.hasLiveDepositedMaterialOverride, emitFluid, isOpaqueMelt, isOpaqueFluid, isTerrestrial);
        if (resolved.columnFlags != expectedFlags) {
            std::fprintf(stderr, "[FAIL] TerrainBranchless: fluid columnFlags mismatch at index=%zu\n", index);
            return false;
        }
    }

    const auto runFlags = [&](const std::vector<FluidFlagCase>& items, bool useBranchless) {
        using namespace engine::branchlessMath;
        using namespace sparseSdf;
        return measureMedianMilliseconds([&]() {
            std::uint64_t sum = 0ULL;
            for (const FluidFlagCase& item : items) {
                const bool isOpaqueMelt = item.fluid.fluidMeltFraction > detail::opaqueMeltFractionThreshold;
                const bool hasConsolidatedIce = allConditionsBranchless(
                    !isOpaqueMelt, item.context.hasWater,
                    maximumBranchlessFloat(item.fluid.surfaceIceCoverFraction,
                                           static_cast<float>(item.context.surfaceIceFraction)) >=
                        engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold);
                const bool emitFluid = allConditionsBranchless(item.fluid.hasFluid, !item.isMolten, !isOpaqueMelt);
                const bool isOpaqueFluid = emitFluid & hasConsolidatedIce;
                const bool isTerrestrial = allConditionsBranchless(!isOpaqueMelt, !item.context.hasWater, emitFluid);
                if (useBranchless) {
                    std::uint32_t flags = 0U;
                    flags = conditionalBitOrUint32(flags,
                                                   anyConditionBranchless(item.context.hasWater,
                                                                          item.context.hasNearbyWaterSurface,
                                                                          emitFluid & (!isOpaqueMelt)),
                                                   sparseSdfColumnFlagHasWater);
                    flags = conditionalBitOrUint32(flags, item.isMolten, sparseSdfColumnFlagMoltenPlate);
                    flags = conditionalBitOrUint32(flags, hasConsolidatedIce, sparseSdfColumnFlagConsolidatedSeaIce);
                    flags = conditionalBitOrUint32(flags, item.context.hasLiveDepositedMaterialOverride,
                                                   sparseSdfColumnFlagLiveDepositedOverride);
                    flags = conditionalBitOrUint32(flags, emitFluid, sparseSdfColumnFlagHasActiveFluidSurface);
                    flags = conditionalBitOrUint32(flags, isOpaqueFluid, sparseSdfColumnFlagIsOpaqueFluid);
                    flags = conditionalBitOrUint32(flags, isTerrestrial, sparseSdfColumnFlagIsTerrestrialFluid);
                    sum += flags & sparseSdfColumnFlagsBitMask;
                } else {
                    sum += assembleColumnFlagsBranchedReference(
                        item.context.hasWater, item.context.hasNearbyWaterSurface, item.isMolten, hasConsolidatedIce,
                        item.context.hasLiveDepositedMaterialOverride, emitFluid, isOpaqueMelt, isOpaqueFluid,
                        isTerrestrial);
                }
            }
            return sum;
        });
    };

    const double flagsMixedBeforeMilliseconds = runFlags(mixedCases, false);
    const double flagsMixedAfterMilliseconds = runFlags(mixedCases, true);
    const double flagsSmoothBeforeMilliseconds = runFlags(smoothCases, false);
    const double flagsSmoothAfterMilliseconds = runFlags(smoothCases, true);
    std::printf("  [Terrain Bench 2] Clipmap columnFlags (32,768 cells): mixed %.3f -> %.3f ms (%.2fx) | smooth %.3f "
                "-> %.3f ms (%.2fx) | bitExact=PASS\n",
                flagsMixedBeforeMilliseconds, flagsMixedAfterMilliseconds,
                flagsMixedBeforeMilliseconds / std::max(flagsMixedAfterMilliseconds, 1.0e-6),
                flagsSmoothBeforeMilliseconds, flagsSmoothAfterMilliseconds,
                flagsSmoothBeforeMilliseconds / std::max(flagsSmoothAfterMilliseconds, 1.0e-6));
    return true;
}

} // namespace

bool checkTerrainBranchlessMath() {
    return verifyAndBenchmarkPackUnorm8x4() && verifyAndBenchmarkFluidFlags() &&
           verifyAndBenchmarkRecipeTopTwoAndQuantizedStratigraphy();
}

} // namespace derivean::terrain::test
