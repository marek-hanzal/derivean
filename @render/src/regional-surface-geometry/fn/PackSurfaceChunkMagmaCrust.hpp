#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Zero-byte chunk-level magma-crust header packed into the final heightfield albedo padding slot (291 / tail.w),
// preserving exact 239-word heightfield stride and safe positive normal float tag (bit 30 = 1, bits 31,29 = 0).
inline constexpr std::size_t surfaceChunkMagmaCrustAlbedoSlot = 291U;
inline constexpr std::uint32_t surfaceChunkMagmaCrustTemperatureMask = 0x0FFFU;
inline constexpr std::uint32_t surfaceChunkMagmaCrustCornerMask = 0x0FU;
inline constexpr std::uint32_t surfaceChunkMagmaCrustFullCoverageBit = 1U << 28U;
inline constexpr float surfaceChunkMagmaCrustTemperatureStepKelvin = 2.0f;

static_assert(isValidHeightfieldPaddingSlot(surfaceChunkMagmaCrustAlbedoSlot));

struct AppliedMagmaCrustVertexSummary {
    float moltenPlateWeight = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    bool overriddenByLiveSurfaceEdit = false;
};

struct SurfaceChunkMagmaCrustAccumulator {
    std::array<float, 4U> cornerMoltenPlateWeights{};
    double bulkTemperatureWeightSum = 0.0;
    double weightedBulkTemperatureKelvin = 0.0;
    float minimumBulkTemperatureKelvin = 1.0e9f;
    float maximumBulkTemperatureKelvin = 0.0f;
    std::uint32_t activeVertexCount = 0U;
    std::uint32_t fullCoverageVertexCount = 0U;
    bool anyLiveSurfaceEditOverride = false;
};

struct UnpackedSurfaceChunkMagmaCrustHeader {
    float bulkTemperatureKelvin = 0.0f;
    std::array<float, 4U> cornerMoltenPlateWeights{};
    bool fullMagmaCoverage = false;
    bool valid = false;
};

inline void accumulateSurfaceChunkMagmaCrustVertex(SurfaceChunkMagmaCrustAccumulator& accumulatorInOut, int gridRow,
                                                   int gridColumn,
                                                   const AppliedMagmaCrustVertexSummary& summary) noexcept {
    constexpr int lastGridIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
    if (summary.overriddenByLiveSurfaceEdit) {
        accumulatorInOut.anyLiveSurfaceEditOverride = true;
    }
    const float clampedWeight = (std::isfinite(summary.moltenPlateWeight) && !summary.overriddenByLiveSurfaceEdit)
                                    ? std::clamp(summary.moltenPlateWeight, 0.0f, 1.0f)
                                    : 0.0f;
    if ((gridRow == 0 || gridRow == lastGridIndex) && (gridColumn == 0 || gridColumn == lastGridIndex)) {
        const std::size_t cornerIndex = (gridRow == lastGridIndex ? 2U : 0U) + (gridColumn == lastGridIndex ? 1U : 0U);
        accumulatorInOut.cornerMoltenPlateWeights[cornerIndex] = clampedWeight;
    }
    if (!(clampedWeight > 1.0e-4f) || !std::isfinite(summary.bulkTemperatureKelvin) ||
        !(summary.bulkTemperatureKelvin > 0.0f)) {
        return;
    }
    ++accumulatorInOut.activeVertexCount;
    if (clampedWeight >= 0.98f) {
        ++accumulatorInOut.fullCoverageVertexCount;
    }
    accumulatorInOut.bulkTemperatureWeightSum += static_cast<double>(clampedWeight);
    accumulatorInOut.weightedBulkTemperatureKelvin +=
        static_cast<double>(clampedWeight) * static_cast<double>(summary.bulkTemperatureKelvin);
    accumulatorInOut.minimumBulkTemperatureKelvin =
        std::min(accumulatorInOut.minimumBulkTemperatureKelvin, summary.bulkTemperatureKelvin);
    accumulatorInOut.maximumBulkTemperatureKelvin =
        std::max(accumulatorInOut.maximumBulkTemperatureKelvin, summary.bulkTemperatureKelvin);
}

[[nodiscard]] inline float packSurfaceChunkMagmaCrustHeaderWord(
    const SurfaceChunkMagmaCrustAccumulator& accumulator) noexcept {
    if (accumulator.activeVertexCount == 0U || !(accumulator.bulkTemperatureWeightSum > 1.0e-5)) {
        return 0.0f;
    }
    const float meanBulkTemperatureKelvin =
        static_cast<float>(accumulator.weightedBulkTemperatureKelvin / accumulator.bulkTemperatureWeightSum);
    const std::uint32_t temperatureCode =
        static_cast<std::uint32_t>(std::lround(std::clamp(meanBulkTemperatureKelvin, 0.0f, 8190.0f) /
                                               surfaceChunkMagmaCrustTemperatureStepKelvin)) &
        surfaceChunkMagmaCrustTemperatureMask;
    const auto quantizeCorner = [](float weight) noexcept -> std::uint32_t {
        return static_cast<std::uint32_t>(std::lround(std::clamp(weight, 0.0f, 1.0f) * 15.0f)) &
               surfaceChunkMagmaCrustCornerMask;
    };
    const float bulkTemperatureSpanKelvin =
        accumulator.maximumBulkTemperatureKelvin - accumulator.minimumBulkTemperatureKelvin;
    const bool fullMagmaCoverage = !accumulator.anyLiveSurfaceEditOverride &&
                                   accumulator.fullCoverageVertexCount == heightfieldVertexCount &&
                                   bulkTemperatureSpanKelvin <= 80.0f;
    const std::uint32_t packedBits = surfaceLayerCoverSentinelTagBits | temperatureCode |
                                     (quantizeCorner(accumulator.cornerMoltenPlateWeights[0U]) << 12U) |
                                     (quantizeCorner(accumulator.cornerMoltenPlateWeights[1U]) << 16U) |
                                     (quantizeCorner(accumulator.cornerMoltenPlateWeights[2U]) << 20U) |
                                     (quantizeCorner(accumulator.cornerMoltenPlateWeights[3U]) << 24U) |
                                     (fullMagmaCoverage ? surfaceChunkMagmaCrustFullCoverageBit : 0U);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline UnpackedSurfaceChunkMagmaCrustHeader unpackSurfaceChunkMagmaCrustHeaderWord(
    float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    if ((bits & surfaceLayerCoverSentinelMaskBits) != surfaceLayerCoverSentinelTagBits) {
        return {};
    }
    constexpr float inverseFourBit = 1.0f / 15.0f;
    return {
        .bulkTemperatureKelvin = static_cast<float>(bits & surfaceChunkMagmaCrustTemperatureMask) *
                                 surfaceChunkMagmaCrustTemperatureStepKelvin,
        .cornerMoltenPlateWeights =
            {
                static_cast<float>((bits >> 12U) & surfaceChunkMagmaCrustCornerMask) * inverseFourBit,
                static_cast<float>((bits >> 16U) & surfaceChunkMagmaCrustCornerMask) * inverseFourBit,
                static_cast<float>((bits >> 20U) & surfaceChunkMagmaCrustCornerMask) * inverseFourBit,
                static_cast<float>((bits >> 24U) & surfaceChunkMagmaCrustCornerMask) * inverseFourBit,
            },
        .fullMagmaCoverage = (bits & surfaceChunkMagmaCrustFullCoverageBit) != 0U,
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

} // namespace derivean::render::world
