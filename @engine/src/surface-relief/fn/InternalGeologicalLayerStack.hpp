#pragma once

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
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
    return branchlessMath::clampFiniteBranchless(value, 0.0f, 1.0f, 0.0f);
}

[[nodiscard]] inline SurfaceMaterialLayerStack sanitizeSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack) noexcept {
    stack.mineralSubstrateAlbedoRgb =
        glm::vec3{branchlessMath::clampFiniteBranchless(stack.mineralSubstrateAlbedoRgb.r, 0.015f, 0.95f, 0.16f),
                  branchlessMath::clampFiniteBranchless(stack.mineralSubstrateAlbedoRgb.g, 0.015f, 0.95f, 0.16f),
                  branchlessMath::clampFiniteBranchless(stack.mineralSubstrateAlbedoRgb.b, 0.015f, 0.95f, 0.16f)};
    stack.soilCoverFraction = clampLayerUnitFraction(stack.soilCoverFraction);
    stack.vegetationCoverFraction = clampLayerUnitFraction(stack.vegetationCoverFraction);
    stack.talusScreeCoverFraction = clampLayerUnitFraction(stack.talusScreeCoverFraction);
    stack.snowBlanketFraction = clampLayerUnitFraction(stack.snowBlanketFraction);
    stack.glacialBlueIceFraction = branchlessMath::selectBranchlessFloat(
        stack.snowBlanketFraction > 1.0e-4f, clampLayerUnitFraction(stack.glacialBlueIceFraction), 0.0f);
    stack.soilRegime =
        branchlessMath::selectBranchlessUint8(stack.soilCoverFraction < 0.02f, surfaceSoilRegimeNone, stack.soilRegime);
    stack.vegetationRegime = branchlessMath::selectBranchlessUint8(stack.vegetationCoverFraction < 0.02f,
                                                                   surfaceVegetationRegimeNone, stack.vegetationRegime);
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
    blended.lithologyFamily =
        branchlessMath::selectBranchlessUint8(weight >= 0.5f, evaluatedStack.lithologyFamily, rawLithologyFamily);
    blended.soilRegime = evaluatedStack.soilRegime;
    blended.vegetationRegime = evaluatedStack.vegetationRegime;
    return sanitizeSurfaceMaterialLayerStack(blended);
}

[[nodiscard]] inline SurfaceMaterialLayerStack applyVolcanicOverlayToSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack baseStack, const glm::vec3& overlayAlbedoRgb, float overlayCoverageWeight,
    float surfaceTemperatureKelvin) noexcept {
    const float coverage = clampLayerUnitFraction(overlayCoverageWeight);
    const float retainBase = 1.0f - coverage;
    const bool thermallyDry =
        branchlessMath::isFiniteFloatBranchless(surfaceTemperatureKelvin) & (surfaceTemperatureKelvin >= 450.0f);
    baseStack.mineralSubstrateAlbedoRgb = glm::mix(baseStack.mineralSubstrateAlbedoRgb, overlayAlbedoRgb, coverage);
    baseStack.soilCoverFraction *= retainBase;
    baseStack.vegetationCoverFraction =
        branchlessMath::selectBranchlessFloat(thermallyDry, 0.0f, baseStack.vegetationCoverFraction * retainBase);
    baseStack.talusScreeCoverFraction *= retainBase;
    baseStack.snowBlanketFraction =
        branchlessMath::selectBranchlessFloat(thermallyDry, 0.0f, baseStack.snowBlanketFraction * retainBase);
    baseStack.lithologyFamily = branchlessMath::selectBranchlessUint8(
        coverage >= 0.5f, surfaceLithologyFamilyBasaltMafic, baseStack.lithologyFamily);
    return sanitizeSurfaceMaterialLayerStack(baseStack);
}

namespace detail {

[[nodiscard]] inline std::uint8_t classifyDominantLithologyFamily(
    double felsicOpticalWeight, double sedimentaryCoverWeight, double sandstoneShare, double shaleShare,
    double carbonateShare, double evaporiteWeight, double volcanicMask, double felsicVolcanicShare,
    double sedimentaryBedResistance, bool prioritizeStratigraphicContrast) noexcept {
    const double clampedResistance = branchlessMath::clampBranchlessDouble(sedimentaryBedResistance, 0.0, 1.0);
    const double resistantScale =
        branchlessMath::selectBranchlessDouble(prioritizeStratigraphicContrast, 0.50 + clampedResistance, 1.0);
    const double shaleScale =
        branchlessMath::selectBranchlessDouble(prioritizeStratigraphicContrast, 1.50 - clampedResistance, 1.0);
    const double effectiveCarbonate = carbonateShare * resistantScale;
    const double effectiveSandstone = sandstoneShare * resistantScale;
    const double effectiveShale = shaleShare * shaleScale;

    const std::uint8_t clasticFamily =
        branchlessMath::selectBranchlessUint8(effectiveShale > effectiveSandstone, surfaceLithologyFamilyShaleFine,
                                              surfaceLithologyFamilySandstoneSedimentary);
    const std::uint8_t sedimentaryFamily = branchlessMath::selectBranchlessUint8(
        (effectiveCarbonate >= effectiveSandstone) & (effectiveCarbonate >= effectiveShale),
        surfaceLithologyFamilyLimestoneCarbonate, clasticFamily);
    const std::uint8_t volcanicFamily = branchlessMath::selectBranchlessUint8(
        felsicVolcanicShare >= 0.50, surfaceLithologyFamilyGraniteFelsic, surfaceLithologyFamilyBasaltMafic);
    const std::uint8_t crystallineFamily = branchlessMath::selectBranchlessUint8(
        felsicOpticalWeight >= 0.40, surfaceLithologyFamilyGraniteFelsic, surfaceLithologyFamilyBasaltMafic);

    const std::uint8_t nonSedimentaryFamily =
        branchlessMath::selectBranchlessUint8(volcanicMask >= 0.45, volcanicFamily, crystallineFamily);
    const std::uint8_t nonEvaporiteFamily = branchlessMath::selectBranchlessUint8(
        (sedimentaryCoverWeight >= 0.35) & (volcanicMask < 0.55), sedimentaryFamily, nonSedimentaryFamily);
    return branchlessMath::selectBranchlessUint8(evaporiteWeight >= 0.35, surfaceLithologyFamilyEvaporite,
                                                 nonEvaporiteFamily);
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
        branchlessMath::updateMaximumCandidateBranchlessUint8Double(
            static_cast<std::uint8_t>(index + 1U), regimeFractions[index], winningSoilRegime, maximumSoilFraction);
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
