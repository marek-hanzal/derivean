#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {

// Strictly positive finite normal IEEE-754 float: bit 29 = 1, bits 30..31 = 0 -> exponent in [64, 127].
// Matches PlanetWaterSurface.{vert,frag}.slang unpacking bit-for-bit:
//   bits  0..7 : breakingWhitecapFoamFraction in [0.0, 1.0] (0..255 / 255.0)
//   bits  8..11: waterPresenceWeight in [0.0, 1.0] (0..15 / 15.0)
//   bits 12..16: shorelineContactOcclusion in [0.0, 1.0] (0..31 / 31.0)
//   bits 17..22: localWaveExposure in [0.0, 1.0] (0..63 / 63.0)
//   bits 23..28: opticalDepthHintMeters sqrt-encoded over [0.0, 256.0] m
inline constexpr std::uint32_t safeWaterSurfaceAttributeExponentTagBits = 0x20000000U;
inline constexpr std::uint32_t waterSurfaceBreakingFoamBitMask = 0xFFU;
inline constexpr std::uint32_t waterSurfacePresenceWeightBitShift = 8U;
inline constexpr std::uint32_t waterSurfacePresenceWeightBitMask = 0x0FU;
inline constexpr std::uint32_t waterSurfaceShorelineOcclusionBitShift = 12U;
inline constexpr std::uint32_t waterSurfaceShorelineOcclusionBitMask = 0x1FU;
inline constexpr std::uint32_t waterSurfaceLocalWaveExposureBitShift = 17U;
inline constexpr std::uint32_t waterSurfaceLocalWaveExposureBitMask = 0x3FU;
inline constexpr std::uint32_t waterSurfaceOpticalDepthHintBitShift = 23U;
inline constexpr std::uint32_t waterSurfaceOpticalDepthHintBitMask = 0x3FU;
inline constexpr float maximumWaterSurfaceAttributeOpticalDepthMeters = 256.0f;
// Signed-sqrt 7-bit velocity component packing over [-8.0, +8.0] m/s (0..126, exact 0.0 at 63):
//   bits  0..6 : evenVertex velocityEastChartMetersPerSecond
//   bits  7..13: evenVertex velocitySouthChartMetersPerSecond
//   bits 14..20: oddVertex velocityEastChartMetersPerSecond
//   bits 21..27: oddVertex velocitySouthChartMetersPerSecond
//   bit  28    : 0, bit 29 = 1 (safeWaterSurfaceAttributeExponentTagBits), bits 30..31 = 0 -> exponent in [64, 95].
inline constexpr float maximumWaterSurfaceVelocityMetersPerSecond = 8.0f;
inline constexpr std::uint32_t waterSurfaceVelocityComponentBitMask = 0x7FU;
inline constexpr std::uint32_t waterSurfaceVelocityZeroCode = 63U;
inline constexpr std::uint32_t waterSurfaceVelocityMaximumCode = 126U;
inline constexpr std::uint32_t waterSurfaceVelocityEvenSouthBitShift = 7U;
inline constexpr std::uint32_t waterSurfaceVelocityOddEastBitShift = 14U;
inline constexpr std::uint32_t waterSurfaceVelocityOddSouthBitShift = 21U;

[[nodiscard]] inline float packWaterSurfaceAttributesToSafeFloat(float breakingWhitecapFoamFraction,
                                                                 float waterPresenceWeight,
                                                                 float shorelineContactOcclusion,
                                                                 float localWaveExposure,
                                                                 float opticalDepthHintMeters) noexcept {
    const float clampedFoam =
        std::isfinite(breakingWhitecapFoamFraction) ? std::clamp(breakingWhitecapFoamFraction, 0.0f, 1.0f) : 0.0f;
    const float clampedPresence =
        std::isfinite(waterPresenceWeight) ? std::clamp(waterPresenceWeight, 0.0f, 1.0f) : 0.0f;
    const float clampedOcclusion =
        std::isfinite(shorelineContactOcclusion) ? std::clamp(shorelineContactOcclusion, 0.0f, 1.0f) : 0.0f;
    const float clampedExposure = std::isfinite(localWaveExposure) ? std::clamp(localWaveExposure, 0.0f, 1.0f) : 0.0f;
    const float clampedDepth =
        std::isfinite(opticalDepthHintMeters)
            ? std::clamp(opticalDepthHintMeters, 0.0f, maximumWaterSurfaceAttributeOpticalDepthMeters)
            : 0.0f;
    const std::uint32_t foamEncoded =
        static_cast<std::uint32_t>(std::lround(clampedFoam * 255.0f)) & waterSurfaceBreakingFoamBitMask;
    const std::uint32_t presenceEncoded =
        static_cast<std::uint32_t>(std::lround(clampedPresence * 15.0f)) & waterSurfacePresenceWeightBitMask;
    const std::uint32_t occlusionEncoded =
        static_cast<std::uint32_t>(std::lround(clampedOcclusion * 31.0f)) & waterSurfaceShorelineOcclusionBitMask;
    const std::uint32_t exposureEncoded =
        static_cast<std::uint32_t>(std::lround(clampedExposure * 63.0f)) & waterSurfaceLocalWaveExposureBitMask;
    const float normalizedSquareRootDepth = std::sqrt(clampedDepth / maximumWaterSurfaceAttributeOpticalDepthMeters);
    const std::uint32_t opticalDepthEncoded =
        static_cast<std::uint32_t>(std::lround(normalizedSquareRootDepth * 63.0f)) &
        waterSurfaceOpticalDepthHintBitMask;
    const std::uint32_t packedBits = safeWaterSurfaceAttributeExponentTagBits | foamEncoded |
                                     (presenceEncoded << waterSurfacePresenceWeightBitShift) |
                                     (occlusionEncoded << waterSurfaceShorelineOcclusionBitShift) |
                                     (exposureEncoded << waterSurfaceLocalWaveExposureBitShift) |
                                     (opticalDepthEncoded << waterSurfaceOpticalDepthHintBitShift);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline float unpackWaterSurfaceBreakingFoam(float packedWord) noexcept {
    return static_cast<float>(std::bit_cast<std::uint32_t>(packedWord) & waterSurfaceBreakingFoamBitMask) *
           (1.0f / 255.0f);
}

[[nodiscard]] inline float unpackWaterSurfacePresenceWeight(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    return static_cast<float>((bits >> waterSurfacePresenceWeightBitShift) & waterSurfacePresenceWeightBitMask) *
           (1.0f / 15.0f);
}

[[nodiscard]] inline float unpackWaterSurfaceShorelineContactOcclusion(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    return static_cast<float>((bits >> waterSurfaceShorelineOcclusionBitShift) &
                              waterSurfaceShorelineOcclusionBitMask) *
           (1.0f / 31.0f);
}

[[nodiscard]] inline float unpackWaterSurfaceLocalWaveExposure(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    return static_cast<float>((bits >> waterSurfaceLocalWaveExposureBitShift) & waterSurfaceLocalWaveExposureBitMask) *
           (1.0f / 63.0f);
}

[[nodiscard]] inline float unpackWaterSurfaceOpticalDepthHintMeters(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    const std::uint32_t encoded = (bits >> waterSurfaceOpticalDepthHintBitShift) & waterSurfaceOpticalDepthHintBitMask;
    const float normalized = static_cast<float>(encoded) * (1.0f / 63.0f);
    return normalized * normalized * maximumWaterSurfaceAttributeOpticalDepthMeters;
}

[[nodiscard]] inline std::uint32_t packWaterSurfaceVelocityComponent7Bit(float velocityMetersPerSecond) noexcept {
    if (!std::isfinite(velocityMetersPerSecond)) {
        return waterSurfaceVelocityZeroCode;
    }
    const float clampedVelocity = std::clamp(velocityMetersPerSecond, -maximumWaterSurfaceVelocityMetersPerSecond,
                                             maximumWaterSurfaceVelocityMetersPerSecond);
    const float normalizedMagnitude = std::sqrt(std::abs(clampedVelocity) / maximumWaterSurfaceVelocityMetersPerSecond);
    const float signedNormalized = clampedVelocity < 0.0f ? -normalizedMagnitude : normalizedMagnitude;
    const auto encoded = static_cast<std::int32_t>(std::lround((signedNormalized + 1.0f) * 63.0f));
    return static_cast<std::uint32_t>(
        std::clamp(encoded, 0, static_cast<std::int32_t>(waterSurfaceVelocityMaximumCode)));
}

[[nodiscard]] inline float unpackWaterSurfaceVelocityComponent7Bit(std::uint32_t code) noexcept {
    const std::uint32_t clampedCode =
        std::min(code & waterSurfaceVelocityComponentBitMask, waterSurfaceVelocityMaximumCode);
    const float signedNormalized = static_cast<float>(static_cast<std::int32_t>(clampedCode) -
                                                      static_cast<std::int32_t>(waterSurfaceVelocityZeroCode)) /
                                   63.0f;
    return signedNormalized * std::abs(signedNormalized) * maximumWaterSurfaceVelocityMetersPerSecond;
}

[[nodiscard]] inline float packWaterSurfaceVelocityPair(float evenEastMetersPerSecond, float evenSouthMetersPerSecond,
                                                        float oddEastMetersPerSecond,
                                                        float oddSouthMetersPerSecond) noexcept {
    const std::uint32_t evenEastCode = packWaterSurfaceVelocityComponent7Bit(evenEastMetersPerSecond);
    const std::uint32_t evenSouthCode = packWaterSurfaceVelocityComponent7Bit(evenSouthMetersPerSecond);
    const std::uint32_t oddEastCode = packWaterSurfaceVelocityComponent7Bit(oddEastMetersPerSecond);
    const std::uint32_t oddSouthCode = packWaterSurfaceVelocityComponent7Bit(oddSouthMetersPerSecond);
    const std::uint32_t packedBits = safeWaterSurfaceAttributeExponentTagBits | evenEastCode |
                                     (evenSouthCode << waterSurfaceVelocityEvenSouthBitShift) |
                                     (oddEastCode << waterSurfaceVelocityOddEastBitShift) |
                                     (oddSouthCode << waterSurfaceVelocityOddSouthBitShift);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline float unpackWaterSurfaceVelocityEastFromPair(float packedWord, bool oddVertex) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    const std::uint32_t shift = oddVertex ? waterSurfaceVelocityOddEastBitShift : 0U;
    return unpackWaterSurfaceVelocityComponent7Bit(bits >> shift);
}

[[nodiscard]] inline float unpackWaterSurfaceVelocitySouthFromPair(float packedWord, bool oddVertex) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    const std::uint32_t shift =
        oddVertex ? waterSurfaceVelocityOddSouthBitShift : waterSurfaceVelocityEvenSouthBitShift;
    return unpackWaterSurfaceVelocityComponent7Bit(bits >> shift);
}

} // namespace derivean::render::world
