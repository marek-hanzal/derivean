#pragma once

#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline GeologicalStackRecipe makeZeroGeologicalStackRecipe() noexcept {
    return GeologicalStackRecipe{
        .beddingTiltDegrees = 0.0,
        .macroDipLimbWavelengthMeters = 0.0,
        .foldAmplitudeMeters = 0.0,
        .foldWavelengthMeters = 0.0,
        .foldAsymmetryFactor = 0.0,
        .faultSpacingMeters = 0.0,
        .faultDipDegrees = 0.0,
        .faultThrowMeters = 0.0,
        .tectonicStrainAmplification = 0.0,
        .radialUpliftStrataBendingGain = 0.0,
        .radialUpliftReferenceOffsetMeters = 0.0,
        .domainWarpMacroAmplitudeMeters = 0.0,
        .domainWarpMacroWavelengthMeters = 0.0,
        .domainWarpMesoAmplitudeMeters = 0.0,
        .domainWarpMesoWavelengthMeters = 0.0,
        .domainWarpMicroAmplitudeMeters = 0.0,
        .domainWarpMicroWavelengthMeters = 0.0,
        .domainWarpVerticalCoupling = 0.0,
        .fabricAnisotropyStrengthScale = 0.0,
        .windAnisotropyErosionScale = 0.0,
        .fabricJointAlignmentStrength = 0.0,
        .stratigraphicReferenceTopOffsetMeters = 0.0,
        .hardnessContrastScale = 0.0,
        .subStrataScaleMeters = 0.0,
        .subStrataThicknessVariance = 0.0,
        .brittlenessContrastScale = 0.0,
        .softLayerRecessDepthMeters = 0.0,
        .hardLedgeProtrusionMeters = 0.0,
        .overhangEnvelopeVerticalMeters = 0.0,
        .gullyIncisionScaleMeters = 0.0,
        .basalArchApertureHeightMeters = 0.0,
        .basalArchSpanWidthMeters = 0.0,
        .basalArchCellSpacingMeters = 0.0,
        .basalArchFloorClearanceMeters = 0.0,
        .precipitateTerraceLipOverhangMeters = 0.0,
        .conjugateJointSetCount = 0U,
        .primaryJointSpacingMeters = 0.0,
        .secondaryJointSpacingMeters = 0.0,
        .jointDipAngleDegrees = 0.0,
        .fractureApertureMeters = 0.0,
        .brittleBreakupThreshold = 0.0,
        .sharpEdgeBevelMeters = 0.0,
        .columnarCoolingJointWeight = 0.0,
        .columnarCoolingCellRadiusMeters = 0.0,
        .columnarCoolingFanTiltStrength = 0.0,
        .columnarStepFractureSpacingMeters = 0.0,
        .facetedPolyhedralBlockWeight = 0.0,
        .facetedPolyhedralBlockScaleMeters = 0.0,
        .embeddedMegablockWeight = 0.0,
        .embeddedMegablockMaximumRadiusMeters = 0.0,
        .talusReposeAngleDegrees = 0.0,
        .talusDepositThicknessMeters = 0.0,
        .talusBenchPeriodMeters = 0.0,
        .soilMantleCapThicknessMeters = 0.0,
        .soilMantleLipOverhangMeters = 0.0,
        .soilHorizonStratificationContrast = 0.0,
        .snowAccumulationThicknessMeters = 0.0,
        .cryosphereIceMantleThicknessMeters = 0.0,
        .cryosphereCrevasseApertureMeters = 0.0,
    };
}

inline void accumulateWeightedGeologicalStackRecipe(const GeologicalStackRecipe& source, double weight,
                                                    GeologicalStackRecipe& targetInOut) noexcept {
    targetInOut.beddingTiltDegrees += weight * source.beddingTiltDegrees;
    targetInOut.macroDipLimbWavelengthMeters += weight * source.macroDipLimbWavelengthMeters;
    targetInOut.foldAmplitudeMeters += weight * source.foldAmplitudeMeters;
    targetInOut.foldWavelengthMeters += weight * source.foldWavelengthMeters;
    targetInOut.foldAsymmetryFactor += weight * source.foldAsymmetryFactor;
    targetInOut.faultSpacingMeters += weight * source.faultSpacingMeters;
    targetInOut.faultDipDegrees += weight * source.faultDipDegrees;
    targetInOut.faultThrowMeters += weight * source.faultThrowMeters;
    targetInOut.tectonicStrainAmplification += weight * source.tectonicStrainAmplification;
    targetInOut.radialUpliftStrataBendingGain += weight * source.radialUpliftStrataBendingGain;
    targetInOut.radialUpliftReferenceOffsetMeters += weight * source.radialUpliftReferenceOffsetMeters;
    targetInOut.domainWarpMacroAmplitudeMeters += weight * source.domainWarpMacroAmplitudeMeters;
    targetInOut.domainWarpMacroWavelengthMeters += weight * source.domainWarpMacroWavelengthMeters;
    targetInOut.domainWarpMesoAmplitudeMeters += weight * source.domainWarpMesoAmplitudeMeters;
    targetInOut.domainWarpMesoWavelengthMeters += weight * source.domainWarpMesoWavelengthMeters;
    targetInOut.domainWarpMicroAmplitudeMeters += weight * source.domainWarpMicroAmplitudeMeters;
    targetInOut.domainWarpMicroWavelengthMeters += weight * source.domainWarpMicroWavelengthMeters;
    targetInOut.domainWarpVerticalCoupling += weight * source.domainWarpVerticalCoupling;
    targetInOut.fabricAnisotropyStrengthScale += weight * source.fabricAnisotropyStrengthScale;
    targetInOut.windAnisotropyErosionScale += weight * source.windAnisotropyErosionScale;
    targetInOut.fabricJointAlignmentStrength += weight * source.fabricJointAlignmentStrength;
    targetInOut.stratigraphicReferenceTopOffsetMeters += weight * source.stratigraphicReferenceTopOffsetMeters;
    targetInOut.hardnessContrastScale += weight * source.hardnessContrastScale;
    targetInOut.subStrataScaleMeters += weight * source.subStrataScaleMeters;
    targetInOut.subStrataThicknessVariance += weight * source.subStrataThicknessVariance;
    targetInOut.brittlenessContrastScale += weight * source.brittlenessContrastScale;
    targetInOut.softLayerRecessDepthMeters += weight * source.softLayerRecessDepthMeters;
    targetInOut.hardLedgeProtrusionMeters += weight * source.hardLedgeProtrusionMeters;
    targetInOut.overhangEnvelopeVerticalMeters += weight * source.overhangEnvelopeVerticalMeters;
    targetInOut.gullyIncisionScaleMeters += weight * source.gullyIncisionScaleMeters;
    targetInOut.basalArchApertureHeightMeters += weight * source.basalArchApertureHeightMeters;
    targetInOut.basalArchSpanWidthMeters += weight * source.basalArchSpanWidthMeters;
    targetInOut.basalArchCellSpacingMeters += weight * source.basalArchCellSpacingMeters;
    targetInOut.basalArchFloorClearanceMeters += weight * source.basalArchFloorClearanceMeters;
    targetInOut.precipitateTerraceLipOverhangMeters += weight * source.precipitateTerraceLipOverhangMeters;
    targetInOut.primaryJointSpacingMeters += weight * source.primaryJointSpacingMeters;
    targetInOut.secondaryJointSpacingMeters += weight * source.secondaryJointSpacingMeters;
    targetInOut.jointDipAngleDegrees += weight * source.jointDipAngleDegrees;
    targetInOut.fractureApertureMeters += weight * source.fractureApertureMeters;
    targetInOut.brittleBreakupThreshold += weight * source.brittleBreakupThreshold;
    targetInOut.sharpEdgeBevelMeters += weight * source.sharpEdgeBevelMeters;
    targetInOut.columnarCoolingJointWeight += weight * source.columnarCoolingJointWeight;
    targetInOut.columnarCoolingCellRadiusMeters += weight * source.columnarCoolingCellRadiusMeters;
    targetInOut.columnarCoolingFanTiltStrength += weight * source.columnarCoolingFanTiltStrength;
    targetInOut.columnarStepFractureSpacingMeters += weight * source.columnarStepFractureSpacingMeters;
    targetInOut.facetedPolyhedralBlockWeight += weight * source.facetedPolyhedralBlockWeight;
    targetInOut.facetedPolyhedralBlockScaleMeters += weight * source.facetedPolyhedralBlockScaleMeters;
    targetInOut.embeddedMegablockWeight += weight * source.embeddedMegablockWeight;
    targetInOut.embeddedMegablockMaximumRadiusMeters += weight * source.embeddedMegablockMaximumRadiusMeters;
    targetInOut.talusReposeAngleDegrees += weight * source.talusReposeAngleDegrees;
    targetInOut.talusDepositThicknessMeters += weight * source.talusDepositThicknessMeters;
    targetInOut.talusBenchPeriodMeters += weight * source.talusBenchPeriodMeters;
    targetInOut.soilMantleCapThicknessMeters += weight * source.soilMantleCapThicknessMeters;
    targetInOut.soilMantleLipOverhangMeters += weight * source.soilMantleLipOverhangMeters;
    targetInOut.soilHorizonStratificationContrast += weight * source.soilHorizonStratificationContrast;
    targetInOut.snowAccumulationThicknessMeters += weight * source.snowAccumulationThicknessMeters;
    targetInOut.cryosphereIceMantleThicknessMeters += weight * source.cryosphereIceMantleThicknessMeters;
    targetInOut.cryosphereCrevasseApertureMeters += weight * source.cryosphereCrevasseApertureMeters;
}

[[nodiscard]] inline GeologicalStackRecipe blendWeightedGeologicalStackRecipes(
    const std::array<const GeologicalStackRecipe*, 4U>& recipes, const std::array<double, 4U>& weights,
    const GeologicalStackRecipe& fallbackRecipe) noexcept {
    double weightSum = 0.0;
    for (std::size_t slot = 0U; slot < 4U; ++slot) {
        if (recipes[slot] != nullptr && weights[slot] > 1.0e-7) {
            weightSum += weights[slot];
        }
    }
    if (!(weightSum > 1.0e-7)) {
        return fallbackRecipe;
    }
    GeologicalStackRecipe blended = makeZeroGeologicalStackRecipe();
    const double inverseWeightSum = 1.0 / weightSum;
    double weightedJointSetCount = 0.0;
    for (std::size_t slot = 0U; slot < 4U; ++slot) {
        if (recipes[slot] != nullptr && weights[slot] > 1.0e-7) {
            const double normalizedWeight = weights[slot] * inverseWeightSum;
            accumulateWeightedGeologicalStackRecipe(*recipes[slot], normalizedWeight, blended);
            weightedJointSetCount += normalizedWeight * static_cast<double>(recipes[slot]->conjugateJointSetCount);
        }
    }
    blended.conjugateJointSetCount = static_cast<std::uint32_t>(std::clamp(std::lround(weightedJointSetCount), 0L, 3L));
    return blended;
}

} // namespace derivean::engine::terrainArchetypes::detail
