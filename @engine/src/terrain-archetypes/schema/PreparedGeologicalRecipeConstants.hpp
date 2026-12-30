#pragma once

#include <cstdint>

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

} // namespace derivean::engine::terrainArchetypes::detail
