#pragma once

#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipe.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipeKey.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrBakeUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::render::proceduralPbrCache {

namespace detail {

[[nodiscard]] inline float sanitizeRecipeFloat(float value, float minimumValue, float maximumValue,
                                               float fallbackValue) noexcept {
    if (!std::isfinite(value)) {
        return fallbackValue;
    }
    return std::clamp(value, minimumValue, maximumValue);
}

[[nodiscard]] inline std::uint64_t quantizeNormalizedBits(float value, float minimumValue, float maximumValue,
                                                          std::uint32_t bitCount) noexcept {
    const float span = std::max(maximumValue - minimumValue, 1.0e-6f);
    const float normalized = std::clamp((value - minimumValue) / span, 0.0f, 1.0f);
    const std::uint64_t maximumBucket = (1ULL << bitCount) - 1ULL;
    return static_cast<std::uint64_t>(std::llround(normalized * static_cast<float>(maximumBucket)));
}

[[nodiscard]] inline std::uint64_t mixSplitMix64(std::uint64_t value) noexcept {
    value += 0x9E3779B97F4A7C15ULL;
    value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31U);
}

} // namespace detail

[[nodiscard]] inline MaterialSurfaceRecipe sanitizeMaterialSurfaceRecipe(
    const MaterialSurfaceRecipe& rawRecipe) noexcept {
    MaterialSurfaceRecipe sanitized{};
    sanitized.grainSizeMeters = detail::sanitizeRecipeFloat(rawRecipe.grainSizeMeters, 0.002f, 2.0f, 0.08f);
    sanitized.beddingFrequencyPerMeter =
        detail::sanitizeRecipeFloat(rawRecipe.beddingFrequencyPerMeter, 0.0f, 4.0f, 0.0f);
    sanitized.fractureDensity = detail::sanitizeRecipeFloat(rawRecipe.fractureDensity, 0.0f, 1.0f, 0.25f);
    sanitized.surfaceRoughnessBase = detail::sanitizeRecipeFloat(rawRecipe.surfaceRoughnessBase, 0.08f, 0.96f, 0.78f);
    sanitized.porosity = detail::sanitizeRecipeFloat(rawRecipe.porosity, 0.0f, 1.0f, 0.25f);
    sanitized.mineralogyTint = glm::vec3{
        detail::sanitizeRecipeFloat(rawRecipe.mineralogyTint.r, 0.01f, 0.96f, 0.28f),
        detail::sanitizeRecipeFloat(rawRecipe.mineralogyTint.g, 0.01f, 0.96f, 0.28f),
        detail::sanitizeRecipeFloat(rawRecipe.mineralogyTint.b, 0.01f, 0.96f, 0.28f),
    };
    sanitized.weatheringAge = detail::sanitizeRecipeFloat(rawRecipe.weatheringAge, 0.0f, 1.0f, 0.35f);
    sanitized.organicLitterFraction = detail::sanitizeRecipeFloat(rawRecipe.organicLitterFraction, 0.0f, 1.0f, 0.0f);
    sanitized.directionalDriftStrength =
        detail::sanitizeRecipeFloat(rawRecipe.directionalDriftStrength, 0.0f, 1.0f, 0.0f);
    sanitized.reliefAmplitude = detail::sanitizeRecipeFloat(rawRecipe.reliefAmplitude, 0.05f, 1.0f, 0.55f);
    sanitized.albedoContrastAmplitude =
        detail::sanitizeRecipeFloat(rawRecipe.albedoContrastAmplitude, 0.02f, 0.35f, 0.14f);
    sanitized.tileWorldSpanMeters = detail::sanitizeRecipeFloat(rawRecipe.tileWorldSpanMeters, 0.5f, 16.0f, 4.0f);
    sanitized.moistureFraction = detail::sanitizeRecipeFloat(rawRecipe.moistureFraction, 0.0f, 1.0f, 0.0f);
    sanitized.crystalSparkleStrength = detail::sanitizeRecipeFloat(rawRecipe.crystalSparkleStrength, 0.0f, 1.0f, 0.0f);
    sanitized.heightBlendContrast = detail::sanitizeRecipeFloat(rawRecipe.heightBlendContrast, 0.04f, 0.45f, 0.18f);
    sanitized.crystallineMosaicStrength =
        detail::sanitizeRecipeFloat(rawRecipe.crystallineMosaicStrength, 0.0f, 1.0f, 0.0f);
    sanitized.clastPackingStrength = detail::sanitizeRecipeFloat(rawRecipe.clastPackingStrength, 0.0f, 1.0f, 0.0f);
    sanitized.polygonalShrinkageStrength =
        detail::sanitizeRecipeFloat(rawRecipe.polygonalShrinkageStrength, 0.0f, 1.0f, 0.0f);
    sanitized.vesicularPoreStrength = detail::sanitizeRecipeFloat(rawRecipe.vesicularPoreStrength, 0.0f, 1.0f, 0.0f);
    sanitized.patternSeed = rawRecipe.patternSeed == 0U ? 1U : rawRecipe.patternSeed;
    return sanitized;
}

[[nodiscard]] inline MaterialSurfaceRecipeKey quantizeMaterialSurfaceRecipeKey(
    const MaterialSurfaceRecipe& rawRecipe) noexcept {
    const MaterialSurfaceRecipe recipe = sanitizeMaterialSurfaceRecipe(rawRecipe);
    const float logarithmicGrain = std::log2(recipe.grainSizeMeters);
    const std::uint64_t grainBits = detail::quantizeNormalizedBits(logarithmicGrain, -9.0f, 1.0f, 6U);
    const std::uint64_t beddingBits = detail::quantizeNormalizedBits(recipe.beddingFrequencyPerMeter, 0.0f, 4.0f, 6U);
    const std::uint64_t fractureBits = detail::quantizeNormalizedBits(recipe.fractureDensity, 0.0f, 1.0f, 6U);
    const std::uint64_t roughnessBits = detail::quantizeNormalizedBits(recipe.surfaceRoughnessBase, 0.08f, 0.96f, 6U);
    const std::uint64_t porosityBits = detail::quantizeNormalizedBits(recipe.porosity, 0.0f, 1.0f, 6U);
    const std::uint64_t weatheringBits = detail::quantizeNormalizedBits(recipe.weatheringAge, 0.0f, 1.0f, 6U);
    const std::uint64_t organicBits = detail::quantizeNormalizedBits(recipe.organicLitterFraction, 0.0f, 1.0f, 6U);
    const std::uint64_t driftBits = detail::quantizeNormalizedBits(recipe.directionalDriftStrength, 0.0f, 1.0f, 6U);
    const std::uint64_t reliefBits = detail::quantizeNormalizedBits(recipe.reliefAmplitude, 0.05f, 1.0f, 6U);
    const std::uint64_t contrastBits = detail::quantizeNormalizedBits(recipe.albedoContrastAmplitude, 0.02f, 0.35f, 5U);
    const std::uint64_t moistureBits = detail::quantizeNormalizedBits(recipe.moistureFraction, 0.0f, 1.0f, 5U);

    const std::uint64_t lowPacked = grainBits | (beddingBits << 6U) | (fractureBits << 12U) | (roughnessBits << 18U) |
                                    (porosityBits << 24U) | (weatheringBits << 30U) | (organicBits << 36U) |
                                    (driftBits << 42U) | (reliefBits << 48U) | (contrastBits << 54U) |
                                    (moistureBits << 59U);

    const std::uint64_t tintRedBits = detail::quantizeNormalizedBits(recipe.mineralogyTint.r, 0.01f, 0.96f, 8U);
    const std::uint64_t tintGreenBits = detail::quantizeNormalizedBits(recipe.mineralogyTint.g, 0.01f, 0.96f, 8U);
    const std::uint64_t tintBlueBits = detail::quantizeNormalizedBits(recipe.mineralogyTint.b, 0.01f, 0.96f, 8U);
    const std::uint64_t tileSpanBits = detail::quantizeNormalizedBits(recipe.tileWorldSpanMeters, 0.5f, 16.0f, 6U);
    const std::uint64_t sparkleBits = detail::quantizeNormalizedBits(recipe.crystalSparkleStrength, 0.0f, 1.0f, 5U);
    const std::uint64_t heightBlendBits = detail::quantizeNormalizedBits(recipe.heightBlendContrast, 0.04f, 0.45f, 5U);
    const std::uint64_t crystallineBits =
        detail::quantizeNormalizedBits(recipe.crystallineMosaicStrength, 0.0f, 1.0f, 6U);
    const std::uint64_t clastBits = detail::quantizeNormalizedBits(recipe.clastPackingStrength, 0.0f, 1.0f, 6U);
    const std::uint64_t polygonalBits =
        detail::quantizeNormalizedBits(recipe.polygonalShrinkageStrength, 0.0f, 1.0f, 6U);
    const std::uint64_t vesicularBits = detail::quantizeNormalizedBits(recipe.vesicularPoreStrength, 0.0f, 1.0f, 6U);

    const std::uint64_t highPacked = tintRedBits | (tintGreenBits << 8U) | (tintBlueBits << 16U) |
                                     (tileSpanBits << 24U) | (sparkleBits << 30U) | (heightBlendBits << 35U) |
                                     (crystallineBits << 40U) | (clastBits << 46U) | (polygonalBits << 52U) |
                                     (vesicularBits << 58U);

    const std::uint64_t combinedHash = detail::mixSplitMix64(
        lowPacked ^ detail::mixSplitMix64(highPacked ^ (static_cast<std::uint64_t>(recipe.patternSeed) << 17U)));
    return MaterialSurfaceRecipeKey{
        .lowPackedParameters = lowPacked,
        .highPackedParameters = highPacked,
        .patternSeed = recipe.patternSeed,
        .reservedPadding = 0U,
        .hashValue = combinedHash,
    };
}

[[nodiscard]] inline ProceduralPbrBakeUniforms buildProceduralPbrBakeUniforms(
    const MaterialSurfaceRecipe& rawRecipe) noexcept {
    const MaterialSurfaceRecipe recipe = sanitizeMaterialSurfaceRecipe(rawRecipe);
    return ProceduralPbrBakeUniforms{
        .grainBeddingFractureRoughness =
            {
                recipe.grainSizeMeters,
                recipe.beddingFrequencyPerMeter,
                recipe.fractureDensity,
                recipe.surfaceRoughnessBase,
            },
        .porosityWeatheringOrganicDrift =
            {
                recipe.porosity,
                recipe.weatheringAge,
                recipe.organicLitterFraction,
                recipe.directionalDriftStrength,
            },
        .mineralogyTintAndRelief =
            {
                recipe.mineralogyTint.r,
                recipe.mineralogyTint.g,
                recipe.mineralogyTint.b,
                recipe.reliefAmplitude,
            },
        .contrastSpanMoistureSparkle =
            {
                recipe.albedoContrastAmplitude,
                recipe.tileWorldSpanMeters,
                recipe.moistureFraction,
                recipe.crystalSparkleStrength,
            },
        .microstructureGeneratorWeights =
            {
                recipe.crystallineMosaicStrength,
                recipe.clastPackingStrength,
                recipe.polygonalShrinkageStrength,
                recipe.vesicularPoreStrength,
            },
        .seedAndDimensions =
            {
                recipe.patternSeed,
                proceduralPbrTileResolution,
                proceduralPbrMipTwoExtent,
                0U,
            },
    };
}

} // namespace derivean::render::proceduralPbrCache
