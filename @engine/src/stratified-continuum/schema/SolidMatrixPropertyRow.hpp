#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// 100% data-driven constitutive row describing one porous solid matrix material.
// Uniform physical laws evaluate this row with zero material-specific code branches.
struct SolidMatrixPropertyRow {
    double solidGrainDensityKilogramsPerCubicMeter = 2'650.0;
    double characteristicGrainDiameterMeters = 2.5e-4;
    double minimumPorosityFraction = 0.02;
    double maximumPorosityFraction = 0.65;
    double percolationCollapsePorosityThreshold = 0.72;
    double residualSaturationFraction = 0.05;
    double vanGenuchtenInverseCapillaryHeadPerMeter = 1.5;
    double vanGenuchtenPoreSizeExponent = 2.2;
    double uncementedTensileStrengthMegapascals = 0.05;
    double cementedTensileStrengthMegapascals = 4.5;
    double shearToTensileStrengthRatio = 2.0;
    double stressLockingScaleMegapascals = 0.35;
    double baselineRecessionRateMetersPerSecond = 1.0e-7;
    double cementationRecessionSuppressionFraction = 0.92;
    double poreSaturationRecessionAmplification = 2.5;
    double brittleDamageRecessionAmplification = 3.0;
    double reactiveSpecificSurfaceAreaPerMeter = 150.0;
    std::uint32_t primaryReactiveSpeciesRowIndex = 0U;
    double solubleSolidMassFraction = 0.35;
    double dryDiffuseReflectance = 0.42;
    std::array<double, 3U> dryDiffuseAlbedoRedGreenBlue{0.42, 0.38, 0.32};
    double drySurfaceRoughness = 0.86;
    std::uint8_t volumetricMatterClassTag = 1U;
    double fractureApertureAtUnitDamageMeters = 2.0e-3;
    double fractureSpacingMeters = 1.0;
};

} // namespace derivean::engine::stratifiedContinuum
