#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Purely data-driven physical mechanism configuration controlling all 5 passes of the 3D Geological VolumeStack.
struct GeologicalStackRecipe {
    // Pass 1: 3D stratigraphic deformation (tilt, asymmetric folds, discontinuous dipping fault planes).
    double beddingTiltDegrees = 0.0;
    double macroDipLimbWavelengthMeters = 0.0;
    double foldAmplitudeMeters = 0.0;
    double foldWavelengthMeters = 120.0;
    double foldAsymmetryFactor = 0.0;
    double faultSpacingMeters = 0.0;
    double faultDipDegrees = 45.0;
    double faultThrowMeters = 0.0;
    double tectonicStrainAmplification = 1.0;
    double radialUpliftStrataBendingGain = 0.0;
    double radialUpliftReferenceOffsetMeters = 0.0;

    // Pass 1b: Multi-scale nested 3D domain warping (macro -> meso -> micro, Nyquist-gated by horizontal filter width)
    // breaking sinusoidal fold and straight joint regularity into organic three-dimensional geological deformation.
    double domainWarpMacroAmplitudeMeters = 0.0;
    double domainWarpMacroWavelengthMeters = 140.0;
    double domainWarpMesoAmplitudeMeters = 0.0;
    double domainWarpMesoWavelengthMeters = 36.0;
    double domainWarpMicroAmplitudeMeters = 0.0;
    double domainWarpMicroWavelengthMeters = 9.5;
    double domainWarpVerticalCoupling = 0.35;

    // Physical anisotropy couplings driven by column lithosphereFabric and prevailing wind vector.
    double fabricAnisotropyStrengthScale = 0.65;
    double windAnisotropyErosionScale = 0.45;
    double fabricJointAlignmentStrength = 0.55;

    // Pass 2: Stratigraphic horizons and deterministic uneven physical sub-strata.
    double stratigraphicReferenceTopOffsetMeters = 0.0;
    double hardnessContrastScale = 1.0;
    double subStrataScaleMeters = 4.5;
    double subStrataThicknessVariance = 0.45;
    double brittlenessContrastScale = 1.0;

    // Pass 3: Differential 3D erosion carving (soft-bed undercuts, hard-ledge overhangs, and stress-locked basal arch
    // apertures carved strictly inside Band A beneath competent caprock lintels).
    double softLayerRecessDepthMeters = 2.4;
    double hardLedgeProtrusionMeters = 1.6;
    double overhangEnvelopeVerticalMeters = 14.0;
    double gullyIncisionScaleMeters = 18.0;
    double basalArchApertureHeightMeters = 0.0;
    double basalArchSpanWidthMeters = 0.0;
    double basalArchCellSpacingMeters = 0.0;
    double basalArchFloorClearanceMeters = 0.0;
    double precipitateTerraceLipOverhangMeters = 0.0;

    // Pass 4: Conjugate 3D brittle fracture planes and block separation.
    std::uint32_t conjugateJointSetCount = 2U;
    double primaryJointSpacingMeters = 7.5;
    double secondaryJointSpacingMeters = 11.0;
    double jointDipAngleDegrees = 72.0;
    double fractureApertureMeters = 0.45;
    double brittleBreakupThreshold = 0.45;
    double sharpEdgeBevelMeters = 0.08;

    // Pass 4b: Prismatic columnar cooling joints, faceted polyhedral rock blocks, and embedded 3D megablocks (2-12 m).
    double columnarCoolingJointWeight = 0.0;
    double columnarCoolingCellRadiusMeters = 0.72;
    double columnarCoolingFanTiltStrength = 0.55;
    double columnarStepFractureSpacingMeters = 1.60;
    double facetedPolyhedralBlockWeight = 0.0;
    double facetedPolyhedralBlockScaleMeters = 5.4;
    double embeddedMegablockWeight = 0.0;
    double embeddedMegablockMaximumRadiusMeters = 4.6;

    // Pass 5: 3D surficial mantle deposition (repose-bounded talus, root-bound soil cap, leeward/ledge snow).
    double talusReposeAngleDegrees = 35.0;
    double talusDepositThicknessMeters = 2.2;
    double talusBenchPeriodMeters = 0.0;
    double soilMantleCapThicknessMeters = 0.55;
    double soilMantleLipOverhangMeters = 0.18;
    double soilHorizonStratificationContrast = 0.0;
    double snowAccumulationThicknessMeters = 0.60;
    double cryosphereIceMantleThicknessMeters = 0.0;
    double cryosphereCrevasseApertureMeters = 0.0;

    bool operator==(const GeologicalStackRecipe&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
