// Cohesive owner (267 lines): hoisted per-recipe/LOD trigonometric constants and provably safe add/carve envelope
// bounds.
#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Hoisted per-recipe + per-LOD scalar and trigonometric constants precomputed once per column/brick to eliminate
// 10+ std::sin/std::cos, 6+ SplitMix64 hashes, and redundant Nyquist smoothsteps on every inner 19^3 voxel.
struct PreparedGeologicalRecipeConstants {
    // Pass 1: warp & deformation constants.
    double cosineTilt = 1.0;
    double sineTilt = 0.0;
    double macroLimbWaveNumber = 0.0;
    double inverseMacroLimbWaveNumber = 0.0;
    double foldBaseAmplitudeMeters = 0.0;
    double foldWavelengthMeters = 120.0;
    double foldWaveNumber = 0.0;
    double asymmetryFactor = 0.0;
    double axialShearCoefficient = 0.0;
    double faultSpacingMeters = 0.0;
    double rawFaultThrowMeters = 0.0;
    double sineFaultDip = 0.0;
    double cosineFaultDip = 1.0;
    double faultBendWaveNumber = 0.0;
    double faultDamageZoneWidthMeters = 1.0;
    double tectonicStrainAmplification = 1.0;
    double radialUpliftGain = 0.0;
    double radialUpliftReferenceOffsetMeters = 0.0;
    double domainWarpMacroWavelength = 140.0;
    double domainWarpMesoWavelength = 36.0;
    double domainWarpMicroWavelength = 9.5;
    double effectiveMacroWarpAmplitude = 0.0;
    double effectiveMesoWarpAmplitude = 0.0;
    double effectiveMicroWarpAmplitude = 0.0;
    double domainWarpVerticalCoupling = 0.35;
    double fabricAnisotropyStrengthScale = 0.65;
    double windAnisotropyErosionScale = 0.45;
    double fabricJointAlignmentStrength = 0.55;
    bool hasAnyDomainWarp = false;
    bool hasFolds = false;
    bool hasFaults = false;

    // Pass 2: horizons & uneven sub-bedding constants.
    double stratigraphicReferenceTopOffsetMeters = 0.0;
    double subStrataScaleMeters = 4.5;
    double inverseSubStrataScaleMeters = 1.0 / 4.5;
    double thicknessVariance = 0.45;
    double hardnessContrast = 1.0;
    double brittlenessContrast = 1.0;

    // Pass 3: differential erosion & basal arch constants.
    double softRecessDepthMeters = 0.0;
    double hardProtrusionMeters = 0.0;
    double precipitateLipMeters = 0.0;
    double envelopeHalfWidthMeters = 14.0;
    double gullyScaleMeters = 18.0;
    double nyquistCarvingGate = 0.0;
    double passThreeInnerAddMeters = 0.0;
    double passThreeOuterAddMeters = 0.0;
    double passThreeInnerCarveMeters = 0.0;
    double passThreeOuterCarveMeters = 0.0;
    double archHeightMeters = 0.0;
    double archSpanWidthMeters = 0.0;
    double archCellSpacingMeters = 0.0;
    double archFloorClearanceMeters = 0.0;
    double archLodGate = 0.0;
    double minimumArchSillMeters = 0.0;
    double maximumArchSillMeters = 0.0;
    bool hasDifferentialCarving = false;
    bool hasBasalArch = false;

    // Pass 4: conjugate brittle fracture constants.
    std::uint32_t jointSetCount = 0U;
    double fractureApertureMeters = 0.0;
    double threeDimensionalLodGate = 0.0;
    double breakupThreshold = 0.45;
    double sineJointDip = 0.0;
    double cosineJointDip = 1.0;
    double primaryJointSpacingBase = 7.5;
    double secondaryJointSpacingBase = 11.0;
    double sharpEdgeBevelMeters = 0.08;
    double passFourOuterAddMeters = 0.0;
    double passFourOuterCarveMeters = 0.0;

    // Pass 5: surficial mantle & exact envelope skip constants.
    double talusBudget = 0.0;
    double sineRepose = 0.0;
    double cosineRepose = 1.0;
    double reposeSlopeTangent = 0.7;
    double talusBenchPeriod = 0.0;
    double soilRecipeCapMeters = 0.0;
    double soilLipOverhangMeters = 0.0;
    double soilStratificationContrast = 0.0;
    double snowRecipeCapMeters = 0.0;
    double cryosphereIceCapMeters = 0.0;
    double cryosphereCrevasseApertureMeters = 0.0;
    double crevasseNyquistBase = 0.0;
    double precipitateAquaticClarityWeight = 0.0;
    double maximumAddEnvelopeMeters = 0.0;
    double maximumCarveEnvelopeMeters = 0.0;
};

[[nodiscard]] inline PreparedGeologicalRecipeConstants prepareGeologicalRecipeConstants(
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double defaultMacroLimbWavelengthMeters = 3'600.0;

    PreparedGeologicalRecipeConstants constants{};
    const double filterWidthMeters = sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    const double threeDimensionalLodGate = evaluateThreeDimensionalLodGate(lodContext);
    constants.threeDimensionalLodGate = threeDimensionalLodGate;

    const double tiltRadians =
        std::clamp(sanitizeFiniteDouble(recipe.beddingTiltDegrees, 0.0), -85.0, 85.0) * degreesToRadians;
    constants.cosineTilt = std::cos(tiltRadians);
    constants.sineTilt = std::sin(tiltRadians);
    const double macroLimbWavelength = recipe.macroDipLimbWavelengthMeters > 1.0 ? recipe.macroDipLimbWavelengthMeters
                                                                                 : defaultMacroLimbWavelengthMeters;
    constants.macroLimbWaveNumber = twoPi / macroLimbWavelength;
    constants.inverseMacroLimbWaveNumber = macroLimbWavelength / twoPi;
    constants.tectonicStrainAmplification = sanitizeNonNegativeDouble(recipe.tectonicStrainAmplification);
    constants.foldBaseAmplitudeMeters = sanitizeNonNegativeDouble(recipe.foldAmplitudeMeters);
    constants.foldWavelengthMeters = sanitizeNonNegativeDouble(recipe.foldWavelengthMeters);
    constants.hasFolds = constants.foldBaseAmplitudeMeters > 1.0e-6 && constants.foldWavelengthMeters > 1.0e-3;
    constants.foldWaveNumber = constants.hasFolds ? (twoPi / constants.foldWavelengthMeters) : 0.0;
    constants.asymmetryFactor = std::clamp(sanitizeFiniteDouble(recipe.foldAsymmetryFactor, 0.0), -0.85, 0.85);
    constants.axialShearCoefficient = 0.25 * constants.asymmetryFactor;
    constants.faultSpacingMeters = sanitizeNonNegativeDouble(recipe.faultSpacingMeters);
    constants.rawFaultThrowMeters = sanitizeFiniteDouble(recipe.faultThrowMeters, 0.0);
    constants.hasFaults = constants.faultSpacingMeters > 1.0e-3 && std::abs(constants.rawFaultThrowMeters) > 1.0e-6;
    const double faultDipRadians =
        std::clamp(sanitizeFiniteDouble(recipe.faultDipDegrees, 45.0), 15.0, 85.0) * degreesToRadians;
    constants.sineFaultDip = std::sin(faultDipRadians);
    constants.cosineFaultDip = std::cos(faultDipRadians);
    constants.faultBendWaveNumber = constants.hasFaults ? (twoPi / (3.2 * constants.faultSpacingMeters)) : 0.0;
    constants.faultDamageZoneWidthMeters =
        constants.hasFaults ? std::clamp(0.06 * constants.faultSpacingMeters, 0.35, 3.0) : 1.0;
    constants.radialUpliftGain = sanitizeNonNegativeDouble(recipe.radialUpliftStrataBendingGain);
    constants.radialUpliftReferenceOffsetMeters = sanitizeFiniteDouble(recipe.radialUpliftReferenceOffsetMeters, 0.0);

    constants.domainWarpMacroWavelength =
        std::max(sanitizeNonNegativeDouble(recipe.domainWarpMacroWavelengthMeters), 1.0);
    constants.domainWarpMesoWavelength =
        std::max(sanitizeNonNegativeDouble(recipe.domainWarpMesoWavelengthMeters), 1.0);
    constants.domainWarpMicroWavelength =
        std::max(sanitizeNonNegativeDouble(recipe.domainWarpMicroWavelengthMeters), 0.5);
    constants.effectiveMacroWarpAmplitude =
        sanitizeNonNegativeDouble(recipe.domainWarpMacroAmplitudeMeters) *
        evaluateWavelengthNyquistWeight(constants.domainWarpMacroWavelength, filterWidthMeters);
    constants.effectiveMesoWarpAmplitude =
        sanitizeNonNegativeDouble(recipe.domainWarpMesoAmplitudeMeters) *
        evaluateWavelengthNyquistWeight(constants.domainWarpMesoWavelength, filterWidthMeters);
    constants.effectiveMicroWarpAmplitude =
        sanitizeNonNegativeDouble(recipe.domainWarpMicroAmplitudeMeters) *
        evaluateWavelengthNyquistWeight(constants.domainWarpMicroWavelength, filterWidthMeters);
    constants.hasAnyDomainWarp = constants.effectiveMacroWarpAmplitude > 1.0e-6 ||
                                 constants.effectiveMesoWarpAmplitude > 1.0e-6 ||
                                 constants.effectiveMicroWarpAmplitude > 1.0e-6;
    constants.domainWarpVerticalCoupling =
        std::clamp(sanitizeFiniteDouble(recipe.domainWarpVerticalCoupling, 0.35), 0.0, 1.0);
    constants.fabricAnisotropyStrengthScale =
        std::clamp(sanitizeNonNegativeDouble(recipe.fabricAnisotropyStrengthScale), 0.0, 2.0);
    constants.windAnisotropyErosionScale =
        std::clamp(sanitizeNonNegativeDouble(recipe.windAnisotropyErosionScale), 0.0, 2.0);
    constants.fabricJointAlignmentStrength =
        std::clamp(sanitizeNonNegativeDouble(recipe.fabricJointAlignmentStrength), 0.0, 1.5);

    constants.stratigraphicReferenceTopOffsetMeters =
        sanitizeFiniteDouble(recipe.stratigraphicReferenceTopOffsetMeters, 0.0);
    constants.subStrataScaleMeters = std::max(sanitizeNonNegativeDouble(recipe.subStrataScaleMeters), 0.25);
    constants.inverseSubStrataScaleMeters = 1.0 / constants.subStrataScaleMeters;
    constants.thicknessVariance = std::clamp(sanitizeFiniteDouble(recipe.subStrataThicknessVariance, 0.45), 0.0, 0.85);
    constants.hardnessContrast = std::clamp(sanitizeFiniteDouble(recipe.hardnessContrastScale, 1.0), 0.10, 2.50);
    constants.brittlenessContrast = std::clamp(sanitizeFiniteDouble(recipe.brittlenessContrastScale, 1.0), 0.10, 2.50);

    constants.softRecessDepthMeters = sanitizeNonNegativeDouble(recipe.softLayerRecessDepthMeters);
    constants.hardProtrusionMeters = sanitizeNonNegativeDouble(recipe.hardLedgeProtrusionMeters);
    constants.precipitateLipMeters = sanitizeNonNegativeDouble(recipe.precipitateTerraceLipOverhangMeters);
    constants.envelopeHalfWidthMeters = std::max(sanitizeNonNegativeDouble(recipe.overhangEnvelopeVerticalMeters), 1.0);
    constants.gullyScaleMeters = std::max(sanitizeNonNegativeDouble(recipe.gullyIncisionScaleMeters), 1.0);
    const bool hasAnyDifferentialAmplitude = constants.softRecessDepthMeters > 1.0e-6 ||
                                             constants.hardProtrusionMeters > 1.0e-6 ||
                                             constants.precipitateLipMeters > 1.0e-6;
    if (hasAnyDifferentialAmplitude && threeDimensionalLodGate > 1.0e-6) {
        const double characteristicWavelength =
            std::max(2.5 * std::max(std::min(constants.subStrataScaleMeters, constants.softRecessDepthMeters +
                                                                                 constants.hardProtrusionMeters +
                                                                                 constants.precipitateLipMeters),
                                    0.5),
                     1.0);
        constants.nyquistCarvingGate =
            evaluateWavelengthNyquistWeight(characteristicWavelength, filterWidthMeters) * threeDimensionalLodGate;
        constants.hasDifferentialCarving = constants.nyquistCarvingGate > 1.0e-6;
    }
    if (constants.hasDifferentialCarving) {
        const double rawInnerAdd = 1.53 * constants.hardProtrusionMeters + 1.01 * constants.precipitateLipMeters + 0.50;
        constants.passThreeOuterAddMeters = std::min(constants.envelopeHalfWidthMeters, rawInnerAdd + 1.50);
        constants.passThreeInnerAddMeters = std::min(rawInnerAdd, 0.80 * constants.passThreeOuterAddMeters);
        const double rawInnerCarve =
            2.12 * constants.softRecessDepthMeters + 1.01 * constants.precipitateLipMeters + 0.50;
        constants.passThreeOuterCarveMeters = std::min(constants.envelopeHalfWidthMeters, rawInnerCarve + 1.50);
        constants.passThreeInnerCarveMeters = std::min(rawInnerCarve, 0.80 * constants.passThreeOuterCarveMeters);
    }

    constants.archHeightMeters = sanitizeNonNegativeDouble(recipe.basalArchApertureHeightMeters);
    constants.archSpanWidthMeters = sanitizeNonNegativeDouble(recipe.basalArchSpanWidthMeters);
    constants.archCellSpacingMeters = sanitizeNonNegativeDouble(recipe.basalArchCellSpacingMeters);
    constants.archFloorClearanceMeters = sanitizeNonNegativeDouble(recipe.basalArchFloorClearanceMeters);
    if (constants.archHeightMeters > 0.5 && constants.archSpanWidthMeters > 1.0 &&
        constants.archCellSpacingMeters > 4.0) {
        constants.archLodGate =
            threeDimensionalLodGate * evaluateWavelengthNyquistWeight(constants.archSpanWidthMeters, filterWidthMeters);
        constants.hasBasalArch = constants.archLodGate > 1.0e-5;
    }
    const double maximumVerticalWarpMeters =
        0.25 *
        (constants.effectiveMacroWarpAmplitude + constants.effectiveMesoWarpAmplitude +
         constants.effectiveMicroWarpAmplitude) *
        constants.domainWarpVerticalCoupling;
    constants.minimumArchSillMeters = -(3.5 + maximumVerticalWarpMeters);
    constants.maximumArchSillMeters = 1.15 * constants.archHeightMeters + maximumVerticalWarpMeters + 4.0;

    constants.jointSetCount = std::min(recipe.conjugateJointSetCount, 3U);
    constants.fractureApertureMeters = sanitizeNonNegativeDouble(recipe.fractureApertureMeters);
    constants.breakupThreshold = std::clamp(sanitizeFiniteDouble(recipe.brittleBreakupThreshold, 0.45), 0.05, 0.95);
    const double jointDipRadians =
        std::clamp(sanitizeFiniteDouble(recipe.jointDipAngleDegrees, 72.0), 30.0, 90.0) * degreesToRadians;
    constants.sineJointDip = std::sin(jointDipRadians);
    constants.cosineJointDip = std::cos(jointDipRadians);
    constants.primaryJointSpacingBase = sanitizeNonNegativeDouble(recipe.primaryJointSpacingMeters);
    constants.secondaryJointSpacingBase = sanitizeNonNegativeDouble(recipe.secondaryJointSpacingMeters);
    constants.sharpEdgeBevelMeters = sanitizeNonNegativeDouble(recipe.sharpEdgeBevelMeters);
    if (constants.jointSetCount > 0U && constants.fractureApertureMeters > 1.0e-4 && threeDimensionalLodGate > 1.0e-6) {
        constants.passFourOuterAddMeters = 0.96 * constants.fractureApertureMeters + 0.05;
        constants.passFourOuterCarveMeters = 13.05 * constants.fractureApertureMeters + 0.05;
    }

    constants.talusBudget = sanitizeNonNegativeDouble(recipe.talusDepositThicknessMeters);
    const double reposeRadians =
        std::clamp(sanitizeFiniteDouble(recipe.talusReposeAngleDegrees, geologicalStackDefaultTalusReposeDegrees), 20.0,
                   48.0) *
        degreesToRadians;
    constants.sineRepose = std::sin(reposeRadians);
    constants.cosineRepose = std::cos(reposeRadians);
    constants.reposeSlopeTangent = constants.sineRepose / std::max(constants.cosineRepose, 1.0e-6);
    constants.talusBenchPeriod = sanitizeNonNegativeDouble(recipe.talusBenchPeriodMeters);
    constants.soilRecipeCapMeters = sanitizeNonNegativeDouble(recipe.soilMantleCapThicknessMeters);
    constants.soilLipOverhangMeters = sanitizeNonNegativeDouble(recipe.soilMantleLipOverhangMeters);
    constants.soilStratificationContrast = sanitizeClampedUnitDouble(recipe.soilHorizonStratificationContrast);
    constants.snowRecipeCapMeters = sanitizeNonNegativeDouble(recipe.snowAccumulationThicknessMeters);
    constants.cryosphereIceCapMeters = sanitizeNonNegativeDouble(recipe.cryosphereIceMantleThicknessMeters);
    constants.cryosphereCrevasseApertureMeters = sanitizeNonNegativeDouble(recipe.cryosphereCrevasseApertureMeters);
    constants.crevasseNyquistBase = evaluateWavelengthNyquistWeight(22.0, filterWidthMeters) * threeDimensionalLodGate;
    constants.precipitateAquaticClarityWeight = evaluateHermiteSmoothStep(0.05, 0.45, constants.precipitateLipMeters);

    const double talusEnvelope = constants.talusBudget > 1.0e-4 ? (1.15 * constants.talusBudget + 3.55) : 0.0;
    const double soilEnvelope = constants.soilRecipeCapMeters > 1.0e-4
                                    ? (constants.soilRecipeCapMeters + constants.soilLipOverhangMeters + 2.55)
                                    : 0.0;
    const double iceEnvelope =
        constants.cryosphereIceCapMeters > 1.0e-4 ? (constants.cryosphereIceCapMeters + 3.85) : 0.0;
    const double snowEnvelope = constants.snowRecipeCapMeters > 1.0e-4 ? (constants.snowRecipeCapMeters + 2.85) : 0.0;
    const double passFiveOuterEnvelope = std::max({talusEnvelope, soilEnvelope, iceEnvelope, snowEnvelope});
    constants.maximumAddEnvelopeMeters =
        std::max({constants.passThreeOuterAddMeters, constants.passFourOuterAddMeters, passFiveOuterEnvelope});
    constants.maximumCarveEnvelopeMeters =
        std::max({constants.passThreeOuterCarveMeters, constants.passFourOuterCarveMeters, passFiveOuterEnvelope});
    return constants;
}

} // namespace derivean::engine::terrainArchetypes::detail
