#pragma once

#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {

// Safe-float tags for Word A:
// - Normal vertex: bit 29 = 1, bits 30..31 = 0 -> IEEE-754 biased exponent in [64, 127].
// - Authoritative full-coverage molten crust vertex: bit 30 = 1, bits 31,29 = 0 -> biased exponent in [128, 191].
// Both encodings produce strictly finite positive normal floats across every 29-bit payload on Metal and DXIL.
inline constexpr std::uint32_t safeSurfaceTemperatureAttributeExponentTagBits = 0x20000000U;
inline constexpr std::uint32_t safeSurfaceTemperatureMoltenPlateExponentTagBits = 0x40000000U;
inline constexpr std::uint32_t surfaceTemperatureCodeMask = 0x7FFFU;
inline constexpr std::uint32_t surfaceTemperatureHighRangeBaseCode = 16384U;
inline constexpr float surfaceTemperatureLowRangeMaximumKelvin = 4095.75f;
inline constexpr float surfaceTemperatureRangeSwitchMidpointKelvin = 4095.875f;
inline constexpr float surfaceTemperatureHighRangeBaseKelvin = 4096.0f;
inline constexpr float surfaceTemperatureMaximumEncodedKelvin = 20479.0f;

inline constexpr std::uint32_t surfaceRoughnessBitShift = 15U;
inline constexpr std::uint32_t surfaceWetnessBitShift = 19U;
inline constexpr std::uint32_t surfaceExposedBedrockStrataBitShift = 23U;
inline constexpr std::uint32_t surfaceMineralGrainScaleBitShift = 27U;
inline constexpr std::uint32_t fourBitSurfaceAttributeMask = 15U;
inline constexpr std::uint32_t twoBitSurfaceAttributeMask = 3U;
inline constexpr std::uint32_t packedSurfaceOpticalAttributeMask = 0x1FFF8000U;

[[nodiscard]] inline std::uint32_t quantizeSurfaceTemperatureKelvinCode(float surfaceTemperatureKelvin) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !(surfaceTemperatureKelvin > 0.0f)) {
        return 0U;
    }
    if (surfaceTemperatureKelvin < surfaceTemperatureRangeSwitchMidpointKelvin) {
        const float clampedLowKelvin =
            std::clamp(surfaceTemperatureKelvin, 0.0f, surfaceTemperatureLowRangeMaximumKelvin);
        return static_cast<std::uint32_t>(std::lround(clampedLowKelvin * 4.0f)) &
               (surfaceTemperatureHighRangeBaseCode - 1U);
    }
    const float clampedHighOffsetKelvin =
        std::clamp(surfaceTemperatureKelvin - surfaceTemperatureHighRangeBaseKelvin, 0.0f,
                   static_cast<float>(surfaceTemperatureHighRangeBaseCode - 1U));
    return (surfaceTemperatureHighRangeBaseCode + static_cast<std::uint32_t>(std::lround(clampedHighOffsetKelvin))) &
           surfaceTemperatureCodeMask;
}

[[nodiscard]] inline std::uint32_t packSurfaceOpticalAttributeBits(
    const engine::surfaceExplorer::SurfaceOpticalProperties& opticalProperties,
    float surfaceTemperatureKelvin = 0.0f) noexcept {
    const auto sanitized =
        engine::surfaceExplorer::sanitizeSurfaceOpticalProperties(opticalProperties, surfaceTemperatureKelvin);
    constexpr float roughnessSpan = engine::surfaceExplorer::maximumSurfaceOpticalRoughness -
                                    engine::surfaceExplorer::minimumSurfaceOpticalRoughness;
    const float normalizedRoughness = std::clamp(
        (sanitized.roughness - engine::surfaceExplorer::minimumSurfaceOpticalRoughness) / roughnessSpan, 0.0f, 1.0f);
    const std::uint32_t roughnessBits =
        static_cast<std::uint32_t>(std::lround(normalizedRoughness * 15.0f)) & fourBitSurfaceAttributeMask;
    const std::uint32_t wetnessBits =
        static_cast<std::uint32_t>(std::lround(sanitized.wetness * 15.0f)) & fourBitSurfaceAttributeMask;
    const std::uint32_t strataBits =
        static_cast<std::uint32_t>(std::lround(sanitized.exposedBedrockStrata * 15.0f)) & fourBitSurfaceAttributeMask;
    const std::uint32_t mineralGrainBits =
        static_cast<std::uint32_t>(std::lround(sanitized.mineralGrainScale * 3.0f)) & twoBitSurfaceAttributeMask;
    return (roughnessBits << surfaceRoughnessBitShift) | (wetnessBits << surfaceWetnessBitShift) |
           (strataBits << surfaceExposedBedrockStrataBitShift) | (mineralGrainBits << surfaceMineralGrainScaleBitShift);
}

// Packs piecewise-linear surface skin temperature [0 .. 20,479 K] (bits 0..14), 14 bits of physical optical
// attributes (roughness [15..18], wetness [19..22], exposedBedrockStrata [23..26], mineralGrainScale [27..28]),
// and a 1-bit authoritative molten-plate flag (bit 30 vs bit 29 safe-float exponent tag) into one GPU word.
[[nodiscard]] inline float packSurfaceTemperatureAndAttributesToSafeFloat(
    float surfaceTemperatureKelvin, const engine::surfaceExplorer::SurfaceOpticalProperties& opticalProperties = {},
    bool authoritativeMoltenPlate = false) noexcept {
    const std::uint32_t temperatureCode = quantizeSurfaceTemperatureKelvinCode(surfaceTemperatureKelvin);
    const std::uint32_t opticalBits = packSurfaceOpticalAttributeBits(opticalProperties, surfaceTemperatureKelvin);
    const std::uint32_t exponentTag = authoritativeMoltenPlate ? safeSurfaceTemperatureMoltenPlateExponentTagBits
                                                               : safeSurfaceTemperatureAttributeExponentTagBits;
    const std::uint32_t packed = exponentTag | opticalBits | temperatureCode;
    return std::bit_cast<float>(packed);
}

[[nodiscard]] inline bool unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(float packedWord) noexcept {
    return (std::bit_cast<std::uint32_t>(packedWord) & safeSurfaceTemperatureMoltenPlateExponentTagBits) != 0U;
}

[[nodiscard]] inline float unpackSurfaceTemperatureKelvinFromSafeFloat(float packedWord) noexcept {
    const std::uint32_t temperatureCode = std::bit_cast<std::uint32_t>(packedWord) & surfaceTemperatureCodeMask;
    if (temperatureCode < surfaceTemperatureHighRangeBaseCode) {
        return static_cast<float>(temperatureCode) * 0.25f;
    }
    return surfaceTemperatureHighRangeBaseKelvin +
           static_cast<float>(temperatureCode - surfaceTemperatureHighRangeBaseCode);
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceOpticalProperties
unpackSurfaceOpticalAttributesFromTemperatureWord(float packedWord, float snowIceCover = 0.0f) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    constexpr float roughnessSpan = engine::surfaceExplorer::maximumSurfaceOpticalRoughness -
                                    engine::surfaceExplorer::minimumSurfaceOpticalRoughness;
    const float roughness =
        engine::surfaceExplorer::minimumSurfaceOpticalRoughness +
        static_cast<float>((bits >> surfaceRoughnessBitShift) & fourBitSurfaceAttributeMask) * (roughnessSpan / 15.0f);
    const float wetness =
        static_cast<float>((bits >> surfaceWetnessBitShift) & fourBitSurfaceAttributeMask) * (1.0f / 15.0f);
    const float exposedBedrockStrata =
        static_cast<float>((bits >> surfaceExposedBedrockStrataBitShift) & fourBitSurfaceAttributeMask) *
        (1.0f / 15.0f);
    const float mineralGrainScale =
        static_cast<float>((bits >> surfaceMineralGrainScaleBitShift) & twoBitSurfaceAttributeMask) * (1.0f / 3.0f);
    return engine::surfaceExplorer::SurfaceOpticalProperties{
        .roughness = roughness,
        .wetness = wetness,
        .exposedBedrockStrata = exposedBedrockStrata,
        .snowIceCover = snowIceCover,
        .mineralGrainScale = mineralGrainScale,
    };
}

[[nodiscard]] inline bool packedSurfaceOpticalAttributesMatch(
    const engine::surfaceExplorer::SurfaceOpticalProperties& first,
    const engine::surfaceExplorer::SurfaceOpticalProperties& second, float firstTemperatureKelvin = 0.0f,
    float secondTemperatureKelvin = 0.0f) noexcept {
    return packSurfaceOpticalAttributeBits(first, firstTemperatureKelvin) ==
           packSurfaceOpticalAttributeBits(second, secondTemperatureKelvin);
}

[[nodiscard]] inline float blendPackedSurfaceTemperatureAndAttributes(float sourcePackedWord, float targetPackedWord,
                                                                      float blendWeight) noexcept {
    if (sourcePackedWord == targetPackedWord) {
        return sourcePackedWord;
    }
    const float clampedWeight = std::clamp(blendWeight, 0.0f, 1.0f);
    const float sourceTemperature = unpackSurfaceTemperatureKelvinFromSafeFloat(sourcePackedWord);
    const float targetTemperature = unpackSurfaceTemperatureKelvinFromSafeFloat(targetPackedWord);
    const float blendedTemperature = sourceTemperature + clampedWeight * (targetTemperature - sourceTemperature);
    const auto sourceOpticalProperties = unpackSurfaceOpticalAttributesFromTemperatureWord(sourcePackedWord);
    const auto targetOpticalProperties = unpackSurfaceOpticalAttributesFromTemperatureWord(targetPackedWord);
    const auto blendedOpticalProperties = engine::surfaceExplorer::blendSurfaceOpticalProperties(
        sourceOpticalProperties, targetOpticalProperties, clampedWeight);
    const bool blendedMoltenPlate = clampedWeight >= 0.5f
                                        ? unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(targetPackedWord)
                                        : unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(sourcePackedWord);
    return packSurfaceTemperatureAndAttributesToSafeFloat(blendedTemperature, blendedOpticalProperties,
                                                          blendedMoltenPlate);
}

} // namespace derivean::render::world
