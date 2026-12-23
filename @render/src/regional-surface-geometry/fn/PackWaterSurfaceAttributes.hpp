#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {

// Strictly positive finite normal IEEE-754 float: bit 29 = 1, bits 30..31 = 0 -> exponent in [64, 127].
// Matches PlanetWaterSurface.{vert,frag}.slang unpacking bit-for-bit:
//   bits  0..7 : breakingWhitecapFoamFraction in [0.0, 1.0]
//   bits  8..15: waterPresenceWeight in [0.0, 1.0]
//   bits 16..22: waterTemperatureKelvin quantized over [250 K, 631 K] in 3 K steps
//   bits 23..28: opticalDepthHintMeters sqrt-encoded over [0.0, 256.0] m
inline constexpr std::uint32_t safeWaterSurfaceAttributeExponentTagBits = 0x20000000U;
inline constexpr std::uint32_t waterSurfaceBreakingFoamBitMask = 0xFFU;
inline constexpr std::uint32_t waterSurfacePresenceWeightBitShift = 8U;
inline constexpr std::uint32_t waterSurfacePresenceWeightBitMask = 0xFFU;
inline constexpr std::uint32_t waterSurfaceTemperatureBitShift = 16U;
inline constexpr std::uint32_t waterSurfaceTemperatureBitMask = 0x7FU;
inline constexpr std::uint32_t waterSurfaceOpticalDepthHintBitShift = 23U;
inline constexpr std::uint32_t waterSurfaceOpticalDepthHintBitMask = 0x3FU;
inline constexpr float minimumWaterSurfaceAttributeTemperatureKelvin = 250.0f;
inline constexpr float waterSurfaceAttributeTemperatureStepKelvin = 3.0f;
inline constexpr float maximumWaterSurfaceAttributeTemperatureKelvin = 631.0f;
inline constexpr float maximumWaterSurfaceAttributeOpticalDepthMeters = 256.0f;

[[nodiscard]] inline float packWaterSurfaceAttributesToSafeFloat(float breakingWhitecapFoamFraction,
                                                                 float waterPresenceWeight,
                                                                 float waterTemperatureKelvin,
                                                                 float opticalDepthHintMeters) noexcept {
    const float clampedFoam =
        std::isfinite(breakingWhitecapFoamFraction) ? std::clamp(breakingWhitecapFoamFraction, 0.0f, 1.0f) : 0.0f;
    const float clampedPresence =
        std::isfinite(waterPresenceWeight) ? std::clamp(waterPresenceWeight, 0.0f, 1.0f) : 0.0f;
    const float clampedTemperature =
        std::isfinite(waterTemperatureKelvin)
            ? std::clamp(waterTemperatureKelvin, minimumWaterSurfaceAttributeTemperatureKelvin,
                         maximumWaterSurfaceAttributeTemperatureKelvin)
            : minimumWaterSurfaceAttributeTemperatureKelvin;
    const float clampedDepth =
        std::isfinite(opticalDepthHintMeters)
            ? std::clamp(opticalDepthHintMeters, 0.0f, maximumWaterSurfaceAttributeOpticalDepthMeters)
            : 0.0f;
    const std::uint32_t foamEncoded =
        static_cast<std::uint32_t>(std::lround(clampedFoam * 255.0f)) & waterSurfaceBreakingFoamBitMask;
    const std::uint32_t presenceEncoded =
        static_cast<std::uint32_t>(std::lround(clampedPresence * 255.0f)) & waterSurfacePresenceWeightBitMask;
    const std::uint32_t temperatureEncoded =
        static_cast<std::uint32_t>(std::lround((clampedTemperature - minimumWaterSurfaceAttributeTemperatureKelvin) /
                                               waterSurfaceAttributeTemperatureStepKelvin)) &
        waterSurfaceTemperatureBitMask;
    const float normalizedSquareRootDepth = std::sqrt(clampedDepth / maximumWaterSurfaceAttributeOpticalDepthMeters);
    const std::uint32_t opticalDepthEncoded =
        static_cast<std::uint32_t>(std::lround(normalizedSquareRootDepth * 63.0f)) &
        waterSurfaceOpticalDepthHintBitMask;
    const std::uint32_t packedBits = safeWaterSurfaceAttributeExponentTagBits | foamEncoded |
                                     (presenceEncoded << waterSurfacePresenceWeightBitShift) |
                                     (temperatureEncoded << waterSurfaceTemperatureBitShift) |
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
           (1.0f / 255.0f);
}

[[nodiscard]] inline float unpackWaterSurfaceTemperatureKelvin(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    const std::uint32_t encoded = (bits >> waterSurfaceTemperatureBitShift) & waterSurfaceTemperatureBitMask;
    return minimumWaterSurfaceAttributeTemperatureKelvin +
           static_cast<float>(encoded) * waterSurfaceAttributeTemperatureStepKelvin;
}

[[nodiscard]] inline float unpackWaterSurfaceOpticalDepthHintMeters(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    const std::uint32_t encoded = (bits >> waterSurfaceOpticalDepthHintBitShift) & waterSurfaceOpticalDepthHintBitMask;
    const float normalized = static_cast<float>(encoded) * (1.0f / 63.0f);
    return normalized * normalized * maximumWaterSurfaceAttributeOpticalDepthMeters;
}

} // namespace derivean::render::world
