#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

// Safe-float tag (bit 29 = 1, bits 30..31 = 0): strictly finite positive normal float on Metal and DXIL.
inline constexpr std::uint32_t safeGeologicalStructureExponentTagBits = 0x20000000U;
inline constexpr std::uint32_t sixBitFabricWeightMask = 63U;
inline constexpr std::uint32_t twelveBitStructureChannelMask = 4095U;

struct UnpackedSurfaceChunkGeologicalStructure {
    glm::vec2 strikeEastSouthChart{1.0f, 0.0f};
    float sedimentaryBeddingWeight = 0.0f;
    float columnarBasaltWeight = 0.0f;
    float metamorphicFoliationWeight = 0.0f;
    float evaporitePolygonsWeight = 0.0f;
    float strikeCoherence = 0.0f;
    float beddingDipRadians = 0.0f;
};

[[nodiscard]] inline std::uint32_t quantizeStructureChannel(float value, float scale, std::uint32_t mask) noexcept {
    const float clamped = std::isfinite(value) ? std::clamp(value, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clamped * scale)) & mask;
}

[[nodiscard]] inline glm::vec4 packSurfaceChunkGeologicalStructureWord(
    const UnpackedSurfaceChunkGeologicalStructure& structure) noexcept {
    glm::vec2 strike = structure.strikeEastSouthChart;
    const float length = std::hypot(strike.x, strike.y);
    strike = (std::isfinite(length) && length > 1.0e-5f) ? (strike / length) : glm::vec2{1.0f, 0.0f};
    if (strike.y < 0.0f || (strike.y == 0.0f && strike.x < 0.0f)) {
        strike = -strike;
    }
    const std::uint32_t packedFabrics =
        safeGeologicalStructureExponentTagBits |
        quantizeStructureChannel(structure.sedimentaryBeddingWeight, 63.0f, sixBitFabricWeightMask) |
        (quantizeStructureChannel(structure.columnarBasaltWeight, 63.0f, sixBitFabricWeightMask) << 6U) |
        (quantizeStructureChannel(structure.metamorphicFoliationWeight, 63.0f, sixBitFabricWeightMask) << 12U) |
        (quantizeStructureChannel(structure.evaporitePolygonsWeight, 63.0f, sixBitFabricWeightMask) << 18U);
    constexpr float inverseHalfPi = static_cast<float>(2.0 / std::numbers::pi);
    const std::uint32_t packedCoherenceDip =
        safeGeologicalStructureExponentTagBits |
        quantizeStructureChannel(structure.strikeCoherence, 4095.0f, twelveBitStructureChannelMask) |
        (quantizeStructureChannel(structure.beddingDipRadians * inverseHalfPi, 4095.0f, twelveBitStructureChannelMask)
         << 12U);
    return {strike.x, strike.y, std::bit_cast<float>(packedFabrics), std::bit_cast<float>(packedCoherenceDip)};
}

[[nodiscard]] inline glm::vec4 neutralPackedGeologicalStructureWord() noexcept {
    return packSurfaceChunkGeologicalStructureWord(UnpackedSurfaceChunkGeologicalStructure{});
}

[[nodiscard]] inline UnpackedSurfaceChunkGeologicalStructure unpackSurfaceChunkGeologicalStructureWord(
    glm::vec4 packedWord) noexcept {
    const std::uint32_t fabricBits = std::bit_cast<std::uint32_t>(packedWord.z);
    const std::uint32_t coherenceDipBits = std::bit_cast<std::uint32_t>(packedWord.w);
    if ((fabricBits & safeGeologicalStructureExponentTagBits) == 0U ||
        (coherenceDipBits & safeGeologicalStructureExponentTagBits) == 0U) {
        return {};
    }
    constexpr float inverseSixBit = 1.0f / 63.0f, inverseTwelveBit = 1.0f / 4095.0f;
    constexpr float halfPi = static_cast<float>(0.5 * std::numbers::pi);
    return {
        .strikeEastSouthChart = {packedWord.x, packedWord.y},
        .sedimentaryBeddingWeight = static_cast<float>(fabricBits & sixBitFabricWeightMask) * inverseSixBit,
        .columnarBasaltWeight = static_cast<float>((fabricBits >> 6U) & sixBitFabricWeightMask) * inverseSixBit,
        .metamorphicFoliationWeight = static_cast<float>((fabricBits >> 12U) & sixBitFabricWeightMask) * inverseSixBit,
        .evaporitePolygonsWeight = static_cast<float>((fabricBits >> 18U) & sixBitFabricWeightMask) * inverseSixBit,
        .strikeCoherence = static_cast<float>(coherenceDipBits & twelveBitStructureChannelMask) * inverseTwelveBit,
        .beddingDipRadians =
            static_cast<float>((coherenceDipBits >> 12U) & twelveBitStructureChannelMask) * inverseTwelveBit * halfPi,
    };
}

[[nodiscard]] inline glm::vec4 blendPackedGeologicalStructureWords(glm::vec4 sourceWord, glm::vec4 targetWord,
                                                                   float blendWeight) noexcept {
    if (sourceWord == targetWord) {
        return sourceWord;
    }
    const float weight = std::clamp(blendWeight, 0.0f, 1.0f);
    const auto source = unpackSurfaceChunkGeologicalStructureWord(sourceWord);
    const auto target = unpackSurfaceChunkGeologicalStructureWord(targetWord);
    glm::vec2 targetStrike = target.strikeEastSouthChart;
    if (source.strikeEastSouthChart.x * targetStrike.x + source.strikeEastSouthChart.y * targetStrike.y < 0.0f) {
        targetStrike = -targetStrike;
    }
    const auto mixFloat = [weight](float first, float second) noexcept {
        return first + weight * (second - first);
    };
    return packSurfaceChunkGeologicalStructureWord({
        .strikeEastSouthChart = {mixFloat(source.strikeEastSouthChart.x, targetStrike.x),
                                 mixFloat(source.strikeEastSouthChart.y, targetStrike.y)},
        .sedimentaryBeddingWeight = mixFloat(source.sedimentaryBeddingWeight, target.sedimentaryBeddingWeight),
        .columnarBasaltWeight = mixFloat(source.columnarBasaltWeight, target.columnarBasaltWeight),
        .metamorphicFoliationWeight = mixFloat(source.metamorphicFoliationWeight, target.metamorphicFoliationWeight),
        .evaporitePolygonsWeight = mixFloat(source.evaporitePolygonsWeight, target.evaporitePolygonsWeight),
        .strikeCoherence = mixFloat(source.strikeCoherence, target.strikeCoherence),
        .beddingDipRadians = mixFloat(source.beddingDipRadians, target.beddingDipRadians),
    });
}

} // namespace derivean::render::world
