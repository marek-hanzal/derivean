#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/constant/SurfaceChunkMagmaCrustConstants.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "regional-surface-geometry/schema/AppliedMagmaCrustVertexSummary.hpp"
#include "regional-surface-geometry/schema/SurfaceChunkMagmaCrustAccumulator.hpp"
#include "regional-surface-geometry/schema/UnpackedSurfaceChunkMagmaCrustHeader.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Authoritative per-vertex gate: true strictly when the CPU melt-crust law reports a full-coverage unedited molten
// plate (excludes dry solid rock, quenched shoreline collars, live bolide craters, and live seismic edits).
[[nodiscard]] inline bool isAuthoritativeMoltenMagmaPlateVertex(
    const AppliedMagmaCrustVertexSummary& summary) noexcept {
    return !summary.overriddenByLiveSurfaceEdit && std::isfinite(summary.moltenPlateWeight) &&
           summary.moltenPlateWeight >= surfaceChunkMagmaCrustAuthoritativeWeightThreshold &&
           std::isfinite(summary.bulkTemperatureKelvin) && summary.bulkTemperatureKelvin > 0.0f;
}

inline void accumulateSurfaceChunkMagmaCrustVertex(SurfaceChunkMagmaCrustAccumulator& accumulatorInOut, int gridRow,
                                                   int gridColumn,
                                                   const AppliedMagmaCrustVertexSummary& summary) noexcept {
    constexpr int lastGridIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
    if (summary.overriddenByLiveSurfaceEdit) {
        accumulatorInOut.anyLiveSurfaceEditOverride = true;
    }
    if (!isAuthoritativeMoltenMagmaPlateVertex(summary)) {
        return;
    }
    const float clampedWeight = std::clamp(summary.moltenPlateWeight, 0.0f, 1.0f);
    if ((gridRow == 0 || gridRow == lastGridIndex) && (gridColumn == 0 || gridColumn == lastGridIndex)) {
        const std::size_t cornerIndex = (gridRow == lastGridIndex ? 2U : 0U) + (gridColumn == lastGridIndex ? 1U : 0U);
        accumulatorInOut.cornerBulkTemperaturesKelvin[cornerIndex] = summary.bulkTemperatureKelvin;
        accumulatorInOut.cornerHasAuthoritativeMoltenPlate[cornerIndex] = true;
    }
    ++accumulatorInOut.authoritativeVertexCount;
    accumulatorInOut.bulkTemperatureWeightSum += static_cast<double>(clampedWeight);
    accumulatorInOut.weightedBulkTemperatureKelvin +=
        static_cast<double>(clampedWeight) * static_cast<double>(summary.bulkTemperatureKelvin);
}

[[nodiscard]] inline float packSurfaceChunkMagmaCrustHeaderWord(const SurfaceChunkMagmaCrustAccumulator& accumulator,
                                                                bool forceWideStep = false) noexcept {
    if (accumulator.authoritativeVertexCount == 0U || !(accumulator.bulkTemperatureWeightSum > 1.0e-5)) {
        return 0.0f;
    }
    const float meanBulkTemperatureKelvin =
        std::clamp(static_cast<float>(accumulator.weightedBulkTemperatureKelvin / accumulator.bulkTemperatureWeightSum),
                   0.0f, 8190.0f);
    std::array<float, 4U> resolvedCorners{};
    float minimumCornerKelvin = 8190.0f;
    float maximumCornerKelvin = 0.0f;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const float cornerKelvin =
            accumulator.cornerHasAuthoritativeMoltenPlate[cornerIndex]
                ? std::clamp(accumulator.cornerBulkTemperaturesKelvin[cornerIndex], 0.0f, 8190.0f)
                : meanBulkTemperatureKelvin;
        resolvedCorners[cornerIndex] = cornerKelvin;
        minimumCornerKelvin = std::min(minimumCornerKelvin, cornerKelvin);
        maximumCornerKelvin = std::max(maximumCornerKelvin, cornerKelvin);
    }
    // Quantize every corner independently onto the same global quantum so adjacent chunks sharing a corner reconstruct
    // identical bulk temperatures with zero chunk-border luminance seams.
    const bool useWideStep = forceWideStep || (maximumCornerKelvin - minimumCornerKelvin) >
                                                  (15.0f * surfaceChunkMagmaCrustFineCornerStepKelvin);
    const float cornerStepKelvin =
        useWideStep ? surfaceChunkMagmaCrustWideCornerStepKelvin : surfaceChunkMagmaCrustFineCornerStepKelvin;
    std::array<float, 4U> quantizedCorners{};
    float quantizedMinimumKelvin = 8190.0f;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const float snapped =
            std::clamp(std::round(resolvedCorners[cornerIndex] / cornerStepKelvin) * cornerStepKelvin, 0.0f, 8190.0f);
        quantizedCorners[cornerIndex] = snapped;
        quantizedMinimumKelvin = std::min(quantizedMinimumKelvin, snapped);
    }
    const std::uint32_t baseTemperatureCode =
        static_cast<std::uint32_t>(std::lround(quantizedMinimumKelvin / surfaceChunkMagmaCrustBaseStepKelvin)) &
        surfaceChunkMagmaCrustTemperatureMask;
    const float baseBulkKelvin = static_cast<float>(baseTemperatureCode) * surfaceChunkMagmaCrustBaseStepKelvin;
    const auto encodeCornerOffset = [baseBulkKelvin, cornerStepKelvin](float cornerKelvin) noexcept -> std::uint32_t {
        const long stepCount = std::lround((cornerKelvin - baseBulkKelvin) / cornerStepKelvin);
        return static_cast<std::uint32_t>(std::clamp(stepCount, 0L, 15L)) & surfaceChunkMagmaCrustCornerMask;
    };
    const std::uint32_t packedBits =
        surfaceLayerCoverSentinelTagBits | baseTemperatureCode | (encodeCornerOffset(quantizedCorners[0U]) << 12U) |
        (encodeCornerOffset(quantizedCorners[1U]) << 16U) | (encodeCornerOffset(quantizedCorners[2U]) << 20U) |
        (encodeCornerOffset(quantizedCorners[3U]) << 24U) | (useWideStep ? surfaceChunkMagmaCrustWideStepBit : 0U);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline UnpackedSurfaceChunkMagmaCrustHeader unpackSurfaceChunkMagmaCrustHeaderWord(
    float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    if ((bits & surfaceLayerCoverSentinelMaskBits) != surfaceLayerCoverSentinelTagBits) {
        return {};
    }
    const float baseBulkKelvin =
        static_cast<float>(bits & surfaceChunkMagmaCrustTemperatureMask) * surfaceChunkMagmaCrustBaseStepKelvin;
    const float cornerStepKelvin = (bits & surfaceChunkMagmaCrustWideStepBit) != 0U
                                       ? surfaceChunkMagmaCrustWideCornerStepKelvin
                                       : surfaceChunkMagmaCrustFineCornerStepKelvin;
    return {
        .cornerBulkTemperaturesKelvin =
            {
                baseBulkKelvin +
                    static_cast<float>((bits >> 12U) & surfaceChunkMagmaCrustCornerMask) * cornerStepKelvin,
                baseBulkKelvin +
                    static_cast<float>((bits >> 16U) & surfaceChunkMagmaCrustCornerMask) * cornerStepKelvin,
                baseBulkKelvin +
                    static_cast<float>((bits >> 20U) & surfaceChunkMagmaCrustCornerMask) * cornerStepKelvin,
                baseBulkKelvin +
                    static_cast<float>((bits >> 24U) & surfaceChunkMagmaCrustCornerMask) * cornerStepKelvin,
            },
        .cornerStepKelvin = cornerStepKelvin,
        .valid = true,
    };
}

inline void writeSurfaceChunkMagmaCrustPadding(
    const SurfaceChunkMagmaCrustAccumulator& accumulator,
    std::array<float, heightfieldVertexCount + 3U>& primaryAlbedosInOut) noexcept {
    const float packedWord = packSurfaceChunkMagmaCrustHeaderWord(accumulator);
    if (packedWord != 0.0f) {
        primaryAlbedosInOut[surfaceChunkMagmaCrustAlbedoSlot] = packedWord;
    }
}

// Smoothly interpolates chunk-level 4-corner magma bulk temperatures during temporal chunk morphs: locks wide
// quantization across mixed-quantum morphs to prevent mid-transition reversals, and ramps molten<->cold boundaries
// smoothly through solidus to 2 K before the synchronized 0.5 binary plate-flag switch while keeping cold chunks 0.0.
[[nodiscard]] inline float blendPackedSurfaceChunkMagmaCrustHeaderWord(float sourceWord, float targetWord,
                                                                       float blendWeight) noexcept {
    if (sourceWord == targetWord) {
        return sourceWord;
    }
    const float clampedWeight = std::clamp(blendWeight, 0.0f, 1.0f);
    if (clampedWeight <= 0.0f) {
        return sourceWord;
    }
    if (clampedWeight >= 1.0f) {
        return targetWord;
    }
    const UnpackedSurfaceChunkMagmaCrustHeader sourceHeader = unpackSurfaceChunkMagmaCrustHeaderWord(sourceWord);
    const UnpackedSurfaceChunkMagmaCrustHeader targetHeader = unpackSurfaceChunkMagmaCrustHeaderWord(targetWord);
    if (!sourceHeader.valid && !targetHeader.valid) {
        return 0.0f;
    }
    constexpr int lastGridIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
    constexpr std::array<std::array<int, 2U>, 4U> cornerCoordinates{
        {{0, 0}, {0, lastGridIndex}, {lastGridIndex, 0}, {lastGridIndex, lastGridIndex}}};
    SurfaceChunkMagmaCrustAccumulator blendedAccumulator{};
    if (sourceHeader.valid && targetHeader.valid) {
        const bool lockWideStep = sourceHeader.cornerStepKelvin > surfaceChunkMagmaCrustFineCornerStepKelvin ||
                                  targetHeader.cornerStepKelvin > surfaceChunkMagmaCrustFineCornerStepKelvin;
        const float wideStep = surfaceChunkMagmaCrustWideCornerStepKelvin;
        for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
            const float sourceCorner = sourceHeader.cornerBulkTemperaturesKelvin[cornerIndex];
            const float targetCorner = targetHeader.cornerBulkTemperaturesKelvin[cornerIndex];
            const float blendedBulkKelvin = sourceCorner + clampedWeight * (targetCorner - sourceCorner);
            float resolvedBulkKelvin = blendedBulkKelvin;
            if (lockWideStep) {
                // Clamp wide-grid rounding into the closed interval of 16 K multiples bounded by [min, max] so
                // fine<->wide transitions remain strictly monotonic in both heating and cooling across all residues.
                const float snapped = std::clamp(std::round(blendedBulkKelvin / wideStep) * wideStep, 0.0f, 8190.0f);
                const float lowerMultiple = std::ceil(std::min(sourceCorner, targetCorner) / wideStep) * wideStep;
                const float upperMultiple = std::floor(std::max(sourceCorner, targetCorner) / wideStep) * wideStep;
                resolvedBulkKelvin =
                    lowerMultiple <= upperMultiple ? std::clamp(snapped, lowerMultiple, upperMultiple) : snapped;
            }
            accumulateSurfaceChunkMagmaCrustVertex(blendedAccumulator, cornerCoordinates[cornerIndex][0U],
                                                   cornerCoordinates[cornerIndex][1U],
                                                   AppliedMagmaCrustVertexSummary{1.0f, resolvedBulkKelvin, false});
        }
        return packSurfaceChunkMagmaCrustHeaderWord(blendedAccumulator, lockWideStep);
    }
    if (sourceHeader.valid) {
        if (clampedWeight >= 0.5f) {
            return targetWord;
        }
        const float activeFraction = std::clamp(1.0f - clampedWeight * 2.0f, 0.0f, 1.0f);
        const bool lockWideStep = sourceHeader.cornerStepKelvin > surfaceChunkMagmaCrustFineCornerStepKelvin;
        for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
            const float rampedKelvin =
                std::max(2.0f, sourceHeader.cornerBulkTemperaturesKelvin[cornerIndex] * activeFraction);
            accumulateSurfaceChunkMagmaCrustVertex(blendedAccumulator, cornerCoordinates[cornerIndex][0U],
                                                   cornerCoordinates[cornerIndex][1U],
                                                   AppliedMagmaCrustVertexSummary{1.0f, rampedKelvin, false});
        }
        return packSurfaceChunkMagmaCrustHeaderWord(blendedAccumulator, lockWideStep);
    }
    if (clampedWeight < 0.5f) {
        return sourceWord;
    }
    const float activeFraction = std::clamp((clampedWeight - 0.5f) * 2.0f, 0.0f, 1.0f);
    const bool lockWideStep = targetHeader.cornerStepKelvin > surfaceChunkMagmaCrustFineCornerStepKelvin;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const float rampedKelvin =
            std::max(2.0f, targetHeader.cornerBulkTemperaturesKelvin[cornerIndex] * activeFraction);
        accumulateSurfaceChunkMagmaCrustVertex(blendedAccumulator, cornerCoordinates[cornerIndex][0U],
                                               cornerCoordinates[cornerIndex][1U],
                                               AppliedMagmaCrustVertexSummary{1.0f, rampedKelvin, false});
    }
    return packSurfaceChunkMagmaCrustHeaderWord(blendedAccumulator, lockWideStep);
}

} // namespace derivean::render::world
