#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline float clampLayerUnitFraction(float value) noexcept {
    return std::isfinite(value) ? std::clamp(value, 0.0f, 1.0f) : 0.0f;
}

[[nodiscard]] inline SurfaceMaterialLayerStack sanitizeSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack) noexcept {
    const auto sanitizeChannel = [](float channel) noexcept -> float {
        return std::isfinite(channel) ? std::clamp(channel, 0.015f, 0.95f) : 0.16f;
    };
    stack.mineralSubstrateAlbedoRgb = glm::vec3{sanitizeChannel(stack.mineralSubstrateAlbedoRgb.r),
                                                sanitizeChannel(stack.mineralSubstrateAlbedoRgb.g),
                                                sanitizeChannel(stack.mineralSubstrateAlbedoRgb.b)};
    stack.soilCoverFraction = clampLayerUnitFraction(stack.soilCoverFraction);
    stack.vegetationCoverFraction = clampLayerUnitFraction(stack.vegetationCoverFraction);
    stack.talusScreeCoverFraction = clampLayerUnitFraction(stack.talusScreeCoverFraction);
    stack.snowBlanketFraction = clampLayerUnitFraction(stack.snowBlanketFraction);
    stack.glacialBlueIceFraction =
        stack.snowBlanketFraction > 1.0e-4f ? clampLayerUnitFraction(stack.glacialBlueIceFraction) : 0.0f;
    if (stack.soilCoverFraction < 0.02f) {
        stack.soilRegime = surfaceSoilRegimeNone;
    }
    if (stack.vegetationCoverFraction < 0.02f) {
        stack.vegetationRegime = surfaceVegetationRegimeNone;
    }
    return stack;
}

[[nodiscard]] inline SurfaceMaterialLayerStack blendSurfaceMaterialLayerStackWithRawCrust(
    const glm::vec3& rawCrustalAlbedoRgb, std::uint8_t rawLithologyFamily,
    const SurfaceMaterialLayerStack& evaluatedStack, float blendWeight) noexcept {
    const float weight = clampLayerUnitFraction(blendWeight);
    SurfaceMaterialLayerStack blended{};
    blended.mineralSubstrateAlbedoRgb = glm::mix(rawCrustalAlbedoRgb, evaluatedStack.mineralSubstrateAlbedoRgb, weight);
    blended.soilCoverFraction = evaluatedStack.soilCoverFraction * weight;
    blended.vegetationCoverFraction = evaluatedStack.vegetationCoverFraction * weight;
    blended.talusScreeCoverFraction = evaluatedStack.talusScreeCoverFraction * weight;
    blended.snowBlanketFraction = evaluatedStack.snowBlanketFraction * weight;
    blended.glacialBlueIceFraction = evaluatedStack.glacialBlueIceFraction;
    blended.lithologyFamily = weight >= 0.5f ? evaluatedStack.lithologyFamily : rawLithologyFamily;
    blended.soilRegime = evaluatedStack.soilRegime;
    blended.vegetationRegime = evaluatedStack.vegetationRegime;
    return sanitizeSurfaceMaterialLayerStack(blended);
}

[[nodiscard]] inline SurfaceMaterialLayerStack applyVolcanicOverlayToSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack baseStack, const glm::vec3& overlayAlbedoRgb, float overlayCoverageWeight,
    float surfaceTemperatureKelvin) noexcept {
    const float coverage = clampLayerUnitFraction(overlayCoverageWeight);
    const float retainBase = 1.0f - coverage;
    const bool thermallyDry = std::isfinite(surfaceTemperatureKelvin) && surfaceTemperatureKelvin >= 450.0f;
    baseStack.mineralSubstrateAlbedoRgb = glm::mix(baseStack.mineralSubstrateAlbedoRgb, overlayAlbedoRgb, coverage);
    baseStack.soilCoverFraction *= retainBase;
    baseStack.vegetationCoverFraction = thermallyDry ? 0.0f : (baseStack.vegetationCoverFraction * retainBase);
    baseStack.talusScreeCoverFraction *= retainBase;
    baseStack.snowBlanketFraction = thermallyDry ? 0.0f : (baseStack.snowBlanketFraction * retainBase);
    if (coverage >= 0.5f) {
        baseStack.lithologyFamily = surfaceLithologyFamilyBasaltMafic;
    }
    return sanitizeSurfaceMaterialLayerStack(baseStack);
}

namespace detail {

[[nodiscard]] inline std::uint8_t classifyDominantLithologyFamily(
    double felsicOpticalWeight, double sedimentaryCoverWeight, double sandstoneShare, double shaleShare,
    double carbonateShare, double evaporiteWeight, double volcanicMask, double felsicVolcanicShare,
    double sedimentaryBedResistance, bool prioritizeStratigraphicContrast) noexcept {
    if (evaporiteWeight >= 0.35) {
        return surfaceLithologyFamilyEvaporite;
    }
    if (sedimentaryCoverWeight >= 0.35 && volcanicMask < 0.55) {
        double effectiveCarbonate = carbonateShare;
        double effectiveSandstone = sandstoneShare;
        double effectiveShale = shaleShare;
        if (prioritizeStratigraphicContrast) {
            const double clampedResistance = std::clamp(sedimentaryBedResistance, 0.0, 1.0);
            effectiveCarbonate *= (0.50 + clampedResistance);
            effectiveSandstone *= (0.50 + clampedResistance);
            effectiveShale *= (1.50 - clampedResistance);
        }
        if (effectiveCarbonate >= effectiveSandstone && effectiveCarbonate >= effectiveShale) {
            return surfaceLithologyFamilyLimestoneCarbonate;
        }
        if (effectiveShale > effectiveSandstone) {
            return surfaceLithologyFamilyShaleFine;
        }
        return surfaceLithologyFamilySandstoneSedimentary;
    }
    if (volcanicMask >= 0.45) {
        return felsicVolcanicShare >= 0.50 ? surfaceLithologyFamilyGraniteFelsic : surfaceLithologyFamilyBasaltMafic;
    }
    return felsicOpticalWeight >= 0.40 ? surfaceLithologyFamilyGraniteFelsic : surfaceLithologyFamilyBasaltMafic;
}

struct SubaerialSurfaceLayerWeights {
    glm::vec3 mineralSubstrateAlbedoRgb{0.18f, 0.16f, 0.14f};
    double exposedBedrockStrata = 0.0;
    double flatness = 0.0;
    double evaporiteWeight = 0.0;
    double aridOchreWeight = 0.0;
    double humidClayWeight = 0.0;
    double moraineWeight = 0.0;
    double aeolianSandWeight = 0.0;
    double deflationLagWeight = 0.0;
    double coastalBeachWeight = 0.0;
    double talusWeight = 0.0;
    double brecciaWeight = 0.0;
    double alluvialWeight = 0.0;
    double sandOverlayWeight = 0.0;
    double seaCliffWeight = 0.0;
    double shorePlatformWeight = 0.0;
    double organicSoilCoverFraction = 0.0;
    double vegetationCoverFraction = 0.0;
    double surfaceWetness = 0.0;
    double snowIceCover = 0.0;
    double glacialBlueIceFraction = 0.0;
    std::uint8_t lithologyFamily = surfaceLithologyFamilyGraniteFelsic;
    std::uint8_t vegetationRegime = surfaceVegetationRegimeNone;
};

[[nodiscard]] inline SurfaceMaterialLayerStack buildSubaerialSurfaceMaterialLayerStack(
    const SubaerialSurfaceLayerWeights& weights) noexcept {
    const double cliffClearance = (1.0 - 0.85 * weights.seaCliffWeight) * (1.0 - 0.90 * weights.shorePlatformWeight);
    const double mantleRetention =
        std::clamp((1.0 - weights.exposedBedrockStrata) * cliffClearance * (1.0 - weights.evaporiteWeight), 0.0, 1.0);
    const double humusLoamFraction = 1.0 - (1.0 - std::clamp(weights.organicSoilCoverFraction, 0.0, 1.0)) *
                                               (1.0 - std::clamp(weights.humidClayWeight * mantleRetention, 0.0, 1.0));
    const double aridOchreClayFraction =
        std::clamp(weights.aridOchreWeight * mantleRetention * (1.0 - 0.85 * weights.aeolianSandWeight), 0.0, 1.0);
    const double glacialRockFlourFraction = std::clamp(0.78 * weights.moraineWeight * mantleRetention, 0.0, 1.0);
    const double aeolianAndBeachSandFraction = std::clamp(
        std::max({weights.aeolianSandWeight * mantleRetention, weights.coastalBeachWeight, weights.sandOverlayWeight}) *
            cliffClearance,
        0.0, 1.0);
    const double wetRiparianSiltFraction =
        std::clamp(std::max(0.70 * weights.alluvialWeight,
                            0.85 * weights.surfaceWetness * (1.0 - weights.exposedBedrockStrata) * weights.flatness) *
                       cliffClearance * (1.0 - weights.evaporiteWeight),
                   0.0, 1.0);
    const double ironDeflationRegolithFraction = std::clamp(weights.deflationLagWeight * mantleRetention, 0.0, 1.0);

    const std::array<double, 6U> regimeFractions{
        humusLoamFraction,           aridOchreClayFraction,   glacialRockFlourFraction,
        aeolianAndBeachSandFraction, wetRiparianSiltFraction, ironDeflationRegolithFraction,
    };
    double maximumSoilFraction = 0.0;
    std::uint8_t winningSoilRegime = surfaceSoilRegimeNone;
    for (std::size_t index = 0U; index < regimeFractions.size(); ++index) {
        if (regimeFractions[index] > maximumSoilFraction) {
            maximumSoilFraction = regimeFractions[index];
            winningSoilRegime = static_cast<std::uint8_t>(index + 1U);
        }
    }

    const double rawTalusScreeFraction =
        std::max({weights.talusWeight, 0.85 * weights.brecciaWeight, 0.75 * weights.moraineWeight});
    const double talusScreeFraction =
        std::clamp(rawTalusScreeFraction * (1.0 - 0.80 * weights.sandOverlayWeight) * cliffClearance, 0.0, 1.0);

    return sanitizeSurfaceMaterialLayerStack(SurfaceMaterialLayerStack{
        .mineralSubstrateAlbedoRgb = weights.mineralSubstrateAlbedoRgb,
        .soilCoverFraction = static_cast<float>(maximumSoilFraction),
        .vegetationCoverFraction = static_cast<float>(weights.vegetationCoverFraction),
        .talusScreeCoverFraction = static_cast<float>(talusScreeFraction),
        .snowBlanketFraction = static_cast<float>(weights.snowIceCover),
        .glacialBlueIceFraction = static_cast<float>(weights.glacialBlueIceFraction),
        .lithologyFamily = weights.lithologyFamily,
        .soilRegime = winningSoilRegime,
        .vegetationRegime = weights.vegetationRegime,
    });
}

} // namespace detail
} // namespace derivean::engine::surfaceExplorer
