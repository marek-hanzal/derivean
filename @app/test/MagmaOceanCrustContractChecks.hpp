// Standalone deterministic CPU/packing contract checks for GPU melt-crust shaders: per-vertex molten-plate isolation
// (dry shoreline collars, live bolide craters, seismic edits), shared-corner global-quantum bulk temperature
// continuity, bit-exact 64-bit uint2 SplitMix64 parity at Earth radius, 4-scale uniform radius parity, and live
// post-overlay magma flow summary verification.
#pragma once

#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/vec2.hpp>
#include <memory>

namespace derivean::application::test {
namespace magmaContractDetail {

struct EmulatedUint64 {
    std::uint32_t low = 0U;
    std::uint32_t high = 0U;
};

[[nodiscard]] inline EmulatedUint64 addEmulatedUint64(EmulatedUint64 firstValue, EmulatedUint64 secondValue) noexcept {
    const std::uint32_t lowSum = firstValue.low + secondValue.low;
    const std::uint32_t carry = lowSum < firstValue.low ? 1U : 0U;
    return {lowSum, firstValue.high + secondValue.high + carry};
}

[[nodiscard]] inline EmulatedUint64 multiplyEmulatedUint64(EmulatedUint64 firstValue,
                                                           EmulatedUint64 secondValue) noexcept {
    const std::uint32_t firstLow = firstValue.low & 0xFFFFU;
    const std::uint32_t firstHigh = firstValue.low >> 16U;
    const std::uint32_t secondLow = secondValue.low & 0xFFFFU;
    const std::uint32_t secondHigh = secondValue.low >> 16U;
    const std::uint32_t product00 = firstLow * secondLow;
    const std::uint32_t product01 = firstLow * secondHigh;
    const std::uint32_t product10 = firstHigh * secondLow;
    const std::uint32_t product11 = firstHigh * secondHigh;
    const std::uint32_t middle = (product00 >> 16U) + (product01 & 0xFFFFU) + (product10 & 0xFFFFU);
    const std::uint32_t resultLow = (product00 & 0xFFFFU) | (middle << 16U);
    const std::uint32_t resultHigh = product11 + (product01 >> 16U) + (product10 >> 16U) + (middle >> 16U) +
                                     firstValue.low * secondValue.high + firstValue.high * secondValue.low;
    return {resultLow, resultHigh};
}

[[nodiscard]] inline EmulatedUint64 shiftRightEmulatedUint64(EmulatedUint64 value, std::uint32_t shiftBits) noexcept {
    return {(value.low >> shiftBits) | (value.high << (32U - shiftBits)), value.high >> shiftBits};
}

[[nodiscard]] inline EmulatedUint64 advanceEmulatedSplitMix64(EmulatedUint64 state) noexcept {
    const auto exclusiveOr = [](EmulatedUint64 firstValue, EmulatedUint64 secondValue) noexcept -> EmulatedUint64 {
        return {firstValue.low ^ secondValue.low, firstValue.high ^ secondValue.high};
    };
    state = addEmulatedUint64(state, {0x7F4A7C15U, 0x9E3779B9U});
    state =
        multiplyEmulatedUint64(exclusiveOr(state, shiftRightEmulatedUint64(state, 30U)), {0x1CE4E5B9U, 0xBF58476DU});
    state =
        multiplyEmulatedUint64(exclusiveOr(state, shiftRightEmulatedUint64(state, 27U)), {0x133111EBU, 0x94D049BBU});
    return exclusiveOr(state, shiftRightEmulatedUint64(state, 31U));
}

[[nodiscard]] inline std::uint64_t advanceNativeSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline bool verifySplitMix64Uint2Parity() noexcept {
    constexpr std::array<std::int32_t, 6U> sampleCells{-6'100'000, -104'513, -1, 0, 1, 6'100'000};
    for (std::size_t scaleIndex = 0U; scaleIndex < engine::surfaceExplorer::magmaCrustScaleCascadeCount; ++scaleIndex) {
        const std::uint64_t scaleSeed =
            0x4D41474D413031ULL ^ engine::surfaceExplorer::magmaCrustScaleCascadeDescriptorAt(scaleIndex).seedSalt;
        for (const std::int32_t cellX : sampleCells) {
            for (const std::int32_t cellY : {-6'095'000, 0, 6'095'000}) {
                const std::uint64_t nativeInput =
                    scaleSeed ^ (static_cast<std::uint64_t>(static_cast<std::int64_t>(cellX)) * 0x9E3779B97F4A7C15ULL) ^
                    (static_cast<std::uint64_t>(static_cast<std::int64_t>(cellY)) * 0xBF58476D1CE4E5B9ULL);
                const std::uint64_t nativeHash = advanceNativeSplitMix64(nativeInput);
                const EmulatedUint64 signedX{static_cast<std::uint32_t>(cellX), cellX < 0 ? 0xFFFFFFFFU : 0U};
                const EmulatedUint64 signedY{static_cast<std::uint32_t>(cellY), cellY < 0 ? 0xFFFFFFFFU : 0U};
                const EmulatedUint64 termX = multiplyEmulatedUint64(signedX, {0x7F4A7C15U, 0x9E3779B9U});
                const EmulatedUint64 termY = multiplyEmulatedUint64(signedY, {0x1CE4E5B9U, 0xBF58476DU});
                const EmulatedUint64 emulatedInput{
                    static_cast<std::uint32_t>(scaleSeed & 0xFFFFFFFFULL) ^ termX.low ^ termY.low,
                    static_cast<std::uint32_t>(scaleSeed >> 32U) ^ termX.high ^ termY.high};
                const EmulatedUint64 emulatedHash = advanceEmulatedSplitMix64(emulatedInput);
                const std::uint64_t recombined = static_cast<std::uint64_t>(emulatedHash.low) |
                                                 (static_cast<std::uint64_t>(emulatedHash.high) << 32U);
                if (recombined != nativeHash) {
                    return false;
                }
            }
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyPerVertexIsolationAndCornerContinuity() noexcept {
    using namespace render::world;
    SurfaceChunkMagmaCrustAccumulator coldAccumulator{};
    if (packSurfaceChunkMagmaCrustHeaderWord(coldAccumulator) != 0.0f) {
        return false;
    }

    // 4 molten corners + interior dry quenched collar (631 K) and interior live bolide crater (1400 K):
    // every interior dry/edited vertex must unpack moltenPlateFlag == false (exact 0.0 GPU weight).
    SurfaceChunkMagmaCrustAccumulator mixedAccumulator{};
    for (int row = 0; row < static_cast<int>(heightfieldVerticesPerSide); ++row) {
        for (int column = 0; column < static_cast<int>(heightfieldVerticesPerSide); ++column) {
            const bool isDryQuenchedCollar = (row >= 5 && row <= 7 && column >= 5 && column <= 7);
            const bool isLiveBolideInterior = (row >= 9 && row <= 11 && column >= 9 && column <= 11);
            const AppliedMagmaCrustVertexSummary summary =
                isDryQuenchedCollar ? AppliedMagmaCrustVertexSummary{0.0f, 1320.0f, false}
                                    : (isLiveBolideInterior ? AppliedMagmaCrustVertexSummary{1.0f, 1982.0f, true}
                                                            : AppliedMagmaCrustVertexSummary{1.0f, 1982.0f, false});
            accumulateSurfaceChunkMagmaCrustVertex(mixedAccumulator, row, column, summary);
            const bool moltenFlag = isAuthoritativeMoltenMagmaPlateVertex(summary);
            const float skinTemperature = isDryQuenchedCollar ? 631.0f : (isLiveBolideInterior ? 1400.0f : 1982.0f);
            const float packedWord = packSurfaceTemperatureAndAttributesToSafeFloat(skinTemperature, {}, moltenFlag);
            if (!std::isfinite(packedWord) || !std::isnormal(packedWord) || !(packedWord > 0.0f) ||
                std::abs(unpackSurfaceTemperatureKelvinFromSafeFloat(packedWord) - skinTemperature) > 0.25f) {
                return false;
            }
            const bool unpackedFlag = unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(packedWord);
            if ((isDryQuenchedCollar || isLiveBolideInterior) ? unpackedFlag : !unpackedFlag) {
                return false;
            }
        }
    }
    const UnpackedSurfaceChunkMagmaCrustHeader unpackedMixed =
        unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(mixedAccumulator));
    if (!unpackedMixed.valid || std::abs(unpackedMixed.cornerBulkTemperaturesKelvin[0U] - 1982.0f) > 2.0f) {
        return false;
    }

    // Shared-corner bulk temperature global-quantum continuity across adjacent chunks with spatial thermal gradient.
    SurfaceChunkMagmaCrustAccumulator westChunk{};
    SurfaceChunkMagmaCrustAccumulator eastChunk{};
    constexpr int last = static_cast<int>(heightfieldVerticesPerSide - 1U);
    accumulateSurfaceChunkMagmaCrustVertex(westChunk, 0, 0, {1.0f, 1891.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(westChunk, 0, last, {1.0f, 1915.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(westChunk, last, 0, {1.0f, 1897.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(westChunk, last, last, {1.0f, 1919.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(eastChunk, 0, 0, {1.0f, 1915.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(eastChunk, 0, last, {1.0f, 1939.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(eastChunk, last, 0, {1.0f, 1919.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(eastChunk, last, last, {1.0f, 1941.0f, false});
    const auto unpackedWest = unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(westChunk));
    const auto unpackedEast = unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(eastChunk));
    const bool sharedCornersBitIdentical =
        unpackedWest.valid && unpackedEast.valid &&
        unpackedWest.cornerBulkTemperaturesKelvin[1U] == unpackedEast.cornerBulkTemperaturesKelvin[0U] &&
        unpackedWest.cornerBulkTemperaturesKelvin[3U] == unpackedEast.cornerBulkTemperaturesKelvin[2U] &&
        std::abs(unpackedWest.cornerBulkTemperaturesKelvin[1U] - 1915.0f) <= 1.0f;

    // Wide-step (16 K) encoding for steep 180 K chunk gradient.
    SurfaceChunkMagmaCrustAccumulator steepChunk{};
    accumulateSurfaceChunkMagmaCrustVertex(steepChunk, 0, 0, {1.0f, 1744.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(steepChunk, 0, last, {1.0f, 1920.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(steepChunk, last, 0, {1.0f, 1760.0f, false});
    accumulateSurfaceChunkMagmaCrustVertex(steepChunk, last, last, {1.0f, 1904.0f, false});
    const auto unpackedSteep = unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(steepChunk));
    return sharedCornersBitIdentical && unpackedSteep.valid && unpackedSteep.cornerStepKelvin == 16.0f &&
           std::abs(unpackedSteep.cornerBulkTemperaturesKelvin[1U] - 1920.0f) <= 8.0f;
}

[[nodiscard]] inline bool verifyPostFlowSummaryAndRadiusParity(
    const engine::surfaceExplorer::SurfaceRelief& activeRelief, double inflatedRadiusMeters) noexcept {
    using namespace engine::surfaceExplorer;
    auto syntheticFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    syntheticFlow->fluidKind = SurfaceFlowFluidKind::Magma;
    syntheticFlow->planetRadiusMeters = 6'371'000.0; // Deliberately stale default radius vs inflatedRadiusMeters.
    syntheticFlow->gridSideCells = 4U;
    syntheticFlow->cellSpacingMeters = 2.0;
    syntheticFlow->halfExtentMeters = 4.0;
    syntheticFlow->edgeBlendMarginMeters = 0.5;
    syntheticFlow->centerDirectionUnit = {0.0, 1.0, 0.0};
    syntheticFlow->eastAxisUnit = {1.0, 0.0, 0.0};
    syntheticFlow->southAxisUnit = {0.0, 0.0, 1.0};
    syntheticFlow->minimumNormalDot = 0.5;
    syntheticFlow->ambientSkinSolidusKelvin = defaultMagmaCrustSolidusKelvin;
    syntheticFlow->ambientSkinLiquidusKelvin = defaultMagmaCrustLiquidusKelvin;
    syntheticFlow->ambientSkinPercolationThreshold = 0.40;
    syntheticFlow->surfaceElevationMeters.assign(16U, 2.0);
    syntheticFlow->temperatureKelvin.assign(16U, 1920.0f);
    syntheticFlow->bulkTemperatureKelvin.assign(16U, 1920.0f);
    syntheticFlow->mobileDepthMeters.assign(16U, 1.5f);
    syntheticFlow->liquidMassFraction.assign(16U, 1.0f);
    syntheticFlow->matteAlbedoRgb.assign(16U, glm::vec3{0.05f, 0.045f, 0.043f});

    SurfaceRelief reliefWithStaleFlowRadius = activeRelief;
    reliefWithStaleFlowRadius.localFlow = syntheticFlow;
    const auto uniforms = render::world::buildMagmaCrustShaderUniforms(SurfaceExplorer{}, inflatedRadiusMeters,
                                                                       &reliefWithStaleFlowRadius);
    const bool radiusAndFourScalesValid =
        uniforms.stateParameters.x > 0.5f &&
        std::abs(uniforms.anchorSurfaceChartAndRadius.w - static_cast<float>(inflatedRadiusMeters)) <= 1.0f &&
        std::abs(uniforms.meltoutBoundsKelvinAndReserved.x -
                 static_cast<float>(magmaCrustSuperheatedMeltoutStartKelvin)) < 1.0f &&
        std::abs(uniforms.scales[3U].baseFractionAndCellSizeMeters.w - 1150.0f) < 1.0f;

    // Live magma flow over a dry planetary sample must report post-flow molten weight (~1.0) and live bulk (1920 K).
    SurfaceMaterialSample drySample{};
    drySample.surfaceTemperatureKelvin = 300.0f;
    drySample.mobileFluidDepthMeters = 0.0f;
    drySample.liquidMassFraction = 0.0f;
    double elevationMeters = 0.0;
    float liveMoltenWeight = 0.0f;
    float liveBulkKelvin = 0.0f;
    const bool applied =
        applyLocalSurfaceFlowOverlayToSurfaceSample(*syntheticFlow, glm::dvec3{0.0, 1.0, 0.0}, 0.25, false, drySample,
                                                    elevationMeters, &liveMoltenWeight, &liveBulkKelvin);
    return radiusAndFourScalesValid && applied && liveMoltenWeight >= 0.98f &&
           std::abs(liveBulkKelvin - 1920.0f) <= 1.0f;
}

} // namespace magmaContractDetail

[[nodiscard]] inline bool verifyMagmaOceanCrustContracts(const engine::surfaceExplorer::SurfaceRelief& activeRelief,
                                                         double inflatedRadiusMeters) noexcept {
    if (!magmaContractDetail::verifySplitMix64Uint2Parity()) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: uint2 SplitMix64 parity check failed\n");
        return false;
    }
    if (!magmaContractDetail::verifyPerVertexIsolationAndCornerContinuity()) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: per-vertex isolation / corner continuity failed\n");
        return false;
    }
    if (!magmaContractDetail::verifyPostFlowSummaryAndRadiusParity(activeRelief, inflatedRadiusMeters)) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: post-flow summary / radius parity check failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
