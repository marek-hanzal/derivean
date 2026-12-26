#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SurfaceChunkLayerRegimeAccumulator.hpp"
#include "regional-surface-geometry/schema/SurfaceChunkLayerSummary.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Safe-float sentinel tag (bit 30 = 1, bit 29 = 0, bit 31 = 0): IEEE-754 biased exponent in [128, 191]
// (strictly finite positive normal floats [2.0 .. 1.8e19]), disjoint from 0x20000000U temperature/albedo words.
inline constexpr std::uint32_t surfaceLayerCoverSentinelTagBits = 0x40000000U;
inline constexpr std::uint32_t surfaceLayerCoverSentinelMaskBits = 0xE0000000U;
inline constexpr std::uint32_t surfaceLayerCoverSevenBitMask = 127U;
inline constexpr std::uint32_t surfaceLayerCoverThreeBitMask = 7U;
inline constexpr std::uint32_t surfaceLayerRegimesEnabledBit = 1U << 9U;
inline constexpr std::uint8_t maximumSurfaceLithologyFamilyCode = 5U, maximumSurfaceSoilRegimeCode = 6U,
                              maximumSurfaceVegetationRegimeCode = 5U;
inline constexpr std::size_t heightfieldVertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
inline constexpr std::size_t surfaceChunkCornerNorthWestTemperatureSlot = 289U;
inline constexpr std::size_t surfaceChunkCornerNorthEastTemperatureSlot = 290U;
inline constexpr std::size_t surfaceChunkCornerSouthWestTemperatureSlot = 291U;
inline constexpr std::size_t surfaceChunkCornerSouthEastAlbedoSlot = 289U;
inline constexpr std::size_t surfaceChunkLayerRegimesAlbedoSlot = 290U;

[[nodiscard]] constexpr bool isValidHeightfieldPaddingSlot(std::size_t slotIndex) noexcept {
    return slotIndex >= heightfieldVertexCount && slotIndex < heightfieldVertexCount + 3U;
}

static_assert(isValidHeightfieldPaddingSlot(surfaceChunkCornerNorthWestTemperatureSlot));
static_assert(isValidHeightfieldPaddingSlot(surfaceChunkCornerNorthEastTemperatureSlot));
static_assert(isValidHeightfieldPaddingSlot(surfaceChunkCornerSouthWestTemperatureSlot));
static_assert(isValidHeightfieldPaddingSlot(surfaceChunkCornerSouthEastAlbedoSlot));
static_assert(isValidHeightfieldPaddingSlot(surfaceChunkLayerRegimesAlbedoSlot));

struct UnpackedSurfaceChunkCornerLayerCover {
    float soilCoverFraction = 0.0f, vegetationCoverFraction = 0.0f;
    float talusScreeCoverFraction = 0.0f, glacialBlueIceFraction = 0.0f;
    bool valid = false;
};

struct UnpackedSurfaceChunkLayerRegimes {
    std::uint8_t lithologyFamily = 0U, soilRegime = 0U, vegetationRegime = 0U;
    bool layeredSurfaceEnabled = false, valid = false;
};

struct PackedSurfaceChunkLayerCoverWords {
    float northWestCornerWord = 0.0f, northEastCornerWord = 0.0f;
    float southWestCornerWord = 0.0f, southEastCornerWord = 0.0f;
    float chunkRegimesWord = 0.0f;
    bool enabled = false;
};

struct ResolvedLayeredSurfaceVertexAlbedo {
    glm::vec3 albedoRgb{};
    float snowIceCover = 0.0f;
    bool isDrySolidLand = false;
};

[[nodiscard]] inline float clampUnitSurfaceLayerFraction(float fraction) noexcept {
    return std::isfinite(fraction) ? std::clamp(fraction, 0.0f, 1.0f) : 0.0f;
}

[[nodiscard]] inline ResolvedLayeredSurfaceVertexAlbedo resolveLayeredSurfaceVertexAlbedo(
    const glm::vec3& matteAlbedoRgb, float opticalSnowIceCover,
    const engine::surfaceExplorer::SurfaceMaterialLayerStack& layerStack, bool layeredSurfaceEnabled,
    bool hasOceanWater, float liquidWaterFraction, bool appliedMagmaCrust, float surfaceTemperatureKelvin) noexcept {
    const bool isDrySolidLand =
        !hasOceanWater && liquidWaterFraction < 0.01f && !appliedMagmaCrust && surfaceTemperatureKelvin < 700.0f;
    if (!layeredSurfaceEnabled || !isDrySolidLand) {
        return {matteAlbedoRgb, opticalSnowIceCover, isDrySolidLand};
    }
    return {layerStack.mineralSubstrateAlbedoRgb, std::max(opticalSnowIceCover, layerStack.snowBlanketFraction), true};
}

[[nodiscard]] inline std::uint32_t quantizeSurfaceLayerCoverSevenBit(float fraction) noexcept {
    return static_cast<std::uint32_t>(std::lround(clampUnitSurfaceLayerFraction(fraction) * 127.0f)) &
           surfaceLayerCoverSevenBitMask;
}

[[nodiscard]] inline float packSurfaceChunkCornerLayerCoverWord(
    const engine::surfaceExplorer::SurfaceMaterialLayerStack& layerStack) noexcept {
    const std::uint32_t packedBits = surfaceLayerCoverSentinelTagBits |
                                     quantizeSurfaceLayerCoverSevenBit(layerStack.soilCoverFraction) |
                                     (quantizeSurfaceLayerCoverSevenBit(layerStack.vegetationCoverFraction) << 7U) |
                                     (quantizeSurfaceLayerCoverSevenBit(layerStack.talusScreeCoverFraction) << 14U) |
                                     (quantizeSurfaceLayerCoverSevenBit(layerStack.glacialBlueIceFraction) << 21U);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline UnpackedSurfaceChunkCornerLayerCover unpackSurfaceChunkCornerLayerCoverWord(
    float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    if ((bits & surfaceLayerCoverSentinelMaskBits) != surfaceLayerCoverSentinelTagBits) {
        return {};
    }
    constexpr float inverseSevenBit = 1.0f / 127.0f;
    return {
        .soilCoverFraction = static_cast<float>(bits & surfaceLayerCoverSevenBitMask) * inverseSevenBit,
        .vegetationCoverFraction = static_cast<float>((bits >> 7U) & surfaceLayerCoverSevenBitMask) * inverseSevenBit,
        .talusScreeCoverFraction = static_cast<float>((bits >> 14U) & surfaceLayerCoverSevenBitMask) * inverseSevenBit,
        .glacialBlueIceFraction = static_cast<float>((bits >> 21U) & surfaceLayerCoverSevenBitMask) * inverseSevenBit,
        .valid = true,
    };
}

[[nodiscard]] inline float packSurfaceChunkLayerRegimesWord(std::uint8_t lithologyFamily, std::uint8_t soilRegime,
                                                            std::uint8_t vegetationRegime,
                                                            bool layeredSurfaceEnabled) noexcept {
    const std::uint32_t packedBits =
        surfaceLayerCoverSentinelTagBits |
        (std::min(lithologyFamily, maximumSurfaceLithologyFamilyCode) & surfaceLayerCoverThreeBitMask) |
        ((std::min(soilRegime, maximumSurfaceSoilRegimeCode) & surfaceLayerCoverThreeBitMask) << 3U) |
        ((std::min(vegetationRegime, maximumSurfaceVegetationRegimeCode) & surfaceLayerCoverThreeBitMask) << 6U) |
        (layeredSurfaceEnabled ? surfaceLayerRegimesEnabledBit : 0U);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline UnpackedSurfaceChunkLayerRegimes unpackSurfaceChunkLayerRegimesWord(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    if ((bits & surfaceLayerCoverSentinelMaskBits) != surfaceLayerCoverSentinelTagBits) {
        return {};
    }
    return {
        .lithologyFamily = static_cast<std::uint8_t>(
            std::min<std::uint32_t>(bits & surfaceLayerCoverThreeBitMask, maximumSurfaceLithologyFamilyCode)),
        .soilRegime = static_cast<std::uint8_t>(
            std::min<std::uint32_t>((bits >> 3U) & surfaceLayerCoverThreeBitMask, maximumSurfaceSoilRegimeCode)),
        .vegetationRegime = static_cast<std::uint8_t>(
            std::min<std::uint32_t>((bits >> 6U) & surfaceLayerCoverThreeBitMask, maximumSurfaceVegetationRegimeCode)),
        .layeredSurfaceEnabled = (bits & surfaceLayerRegimesEnabledBit) != 0U,
        .valid = true,
    };
}

template <std::size_t bucketCount>
[[nodiscard]] inline std::uint8_t selectDominantLayerHistogramIndex(const std::array<float, bucketCount>& weights,
                                                                    std::size_t firstIndex,
                                                                    float minimumWinningWeight) noexcept {
    std::uint8_t winningIndex = 0U;
    float bestWeight = minimumWinningWeight;
    for (std::size_t bucketIndex = firstIndex; bucketIndex < bucketCount; ++bucketIndex) {
        if (weights[bucketIndex] > bestWeight) {
            bestWeight = weights[bucketIndex];
            winningIndex = static_cast<std::uint8_t>(bucketIndex);
        }
    }
    return winningIndex;
}

inline void accumulateSurfaceChunkLayerVertex(SurfaceChunkLayerRegimeAccumulator& accumulatorInOut, int gridRow,
                                              int gridColumn,
                                              const engine::surfaceExplorer::SurfaceMaterialLayerStack& layerStack,
                                              bool isDrySolidLand) noexcept {
    constexpr int lastGridIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
    if ((gridRow == 0 || gridRow == lastGridIndex) && (gridColumn == 0 || gridColumn == lastGridIndex)) {
        const std::size_t cornerIndex = (gridRow == lastGridIndex ? 2U : 0U) + (gridColumn == lastGridIndex ? 1U : 0U);
        accumulatorInOut.cornerLayerStacks[cornerIndex] =
            isDrySolidLand ? layerStack
                           : engine::surfaceExplorer::SurfaceMaterialLayerStack{
                                 .mineralSubstrateAlbedoRgb = layerStack.mineralSubstrateAlbedoRgb,
                                 .lithologyFamily = layerStack.lithologyFamily,
                             };
    }
    const std::size_t lithologyIndex =
        std::min<std::size_t>(layerStack.lithologyFamily, maximumSurfaceLithologyFamilyCode);
    accumulatorInOut.allVertexLithologyWeights[lithologyIndex] += 1.0f;
    if (!isDrySolidLand) {
        return;
    }
    ++accumulatorInOut.dryLandVertexCount;
    accumulatorInOut.dryLithologyWeights[lithologyIndex] += 1.0f;
    if (layerStack.soilRegime >= 1U && layerStack.soilRegime <= maximumSurfaceSoilRegimeCode) {
        accumulatorInOut.soilRegimeWeights[layerStack.soilRegime] +=
            clampUnitSurfaceLayerFraction(layerStack.soilCoverFraction);
    }
    if (layerStack.vegetationRegime >= 1U && layerStack.vegetationRegime <= maximumSurfaceVegetationRegimeCode) {
        accumulatorInOut.vegetationRegimeWeights[layerStack.vegetationRegime] +=
            clampUnitSurfaceLayerFraction(layerStack.vegetationCoverFraction);
    }
}

[[nodiscard]] inline PackedSurfaceChunkLayerCoverWords finalizeSurfaceChunkLayerCoverWords(
    const SurfaceChunkLayerRegimeAccumulator& accumulator, bool layeredSurfaceEnabled,
    SurfaceChunkLayerSummary* summaryOut = nullptr) noexcept {
    if (!layeredSurfaceEnabled) {
        if (summaryOut != nullptr) {
            *summaryOut = {};
        }
        return {};
    }
    const auto& lithologyHistogram =
        accumulator.dryLandVertexCount > 0U ? accumulator.dryLithologyWeights : accumulator.allVertexLithologyWeights;
    const std::uint8_t dominantLithology = selectDominantLayerHistogramIndex(lithologyHistogram, 0U, -1.0f);
    const std::uint8_t dominantSoil = selectDominantLayerHistogramIndex(accumulator.soilRegimeWeights, 1U, 0.0f);
    const std::uint8_t dominantVegetation =
        selectDominantLayerHistogramIndex(accumulator.vegetationRegimeWeights, 1U, 0.0f);
    float cornerGlacialBlueIceSum = 0.0f;
    for (const auto& cornerStack : accumulator.cornerLayerStacks) {
        cornerGlacialBlueIceSum += clampUnitSurfaceLayerFraction(cornerStack.glacialBlueIceFraction);
    }
    if (summaryOut != nullptr) {
        *summaryOut = {dominantLithology,
                       dominantSoil,
                       dominantVegetation,
                       std::clamp(0.25f * cornerGlacialBlueIceSum, 0.0f, 1.0f),
                       true,
                       dominantVegetation != 0U};
    }
    return {
        .northWestCornerWord = packSurfaceChunkCornerLayerCoverWord(accumulator.cornerLayerStacks[0U]),
        .northEastCornerWord = packSurfaceChunkCornerLayerCoverWord(accumulator.cornerLayerStacks[1U]),
        .southWestCornerWord = packSurfaceChunkCornerLayerCoverWord(accumulator.cornerLayerStacks[2U]),
        .southEastCornerWord = packSurfaceChunkCornerLayerCoverWord(accumulator.cornerLayerStacks[3U]),
        .chunkRegimesWord = packSurfaceChunkLayerRegimesWord(dominantLithology, dominantSoil, dominantVegetation, true),
        .enabled = true,
    };
}

inline void writeSurfaceChunkLayerCoverPadding(
    const PackedSurfaceChunkLayerCoverWords& packedWords,
    std::array<float, heightfieldVertexCount + 3U>& primaryTemperaturesInOut,
    std::array<float, heightfieldVertexCount + 3U>& primaryAlbedosInOut) noexcept {
    if (!packedWords.enabled) {
        return;
    }
    primaryTemperaturesInOut[surfaceChunkCornerNorthWestTemperatureSlot] = packedWords.northWestCornerWord;
    primaryTemperaturesInOut[surfaceChunkCornerNorthEastTemperatureSlot] = packedWords.northEastCornerWord;
    primaryTemperaturesInOut[surfaceChunkCornerSouthWestTemperatureSlot] = packedWords.southWestCornerWord;
    primaryAlbedosInOut[surfaceChunkCornerSouthEastAlbedoSlot] = packedWords.southEastCornerWord;
    primaryAlbedosInOut[surfaceChunkLayerRegimesAlbedoSlot] = packedWords.chunkRegimesWord;
}

} // namespace derivean::render::world
