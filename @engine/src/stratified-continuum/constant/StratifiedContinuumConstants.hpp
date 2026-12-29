#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Fixed table dimensions for 100% data-driven solid, carrier fluid, and reactive solute rows.
inline constexpr std::size_t solidConstituentEndMemberCount = 7U;
inline constexpr std::size_t maximumSolidMaterialRows = 8U;
inline constexpr std::size_t maximumCarrierFluidRows = 4U;
inline constexpr std::size_t maximumReactiveSoluteSpeciesCount = 4U;
inline constexpr std::size_t defaultMaximumArchivedMutatedTiles = 512U;

// Default tile dimensions (128x128 columns at 0.5-1.0 m horizontal spacing).
inline constexpr std::uint32_t defaultTileColumnCountEast = 128U;
inline constexpr std::uint32_t defaultTileColumnCountNorth = 128U;
inline constexpr double defaultColumnSpacingMeters = 1.0;

// Fundamental SI reference constants.
inline constexpr double standardSurfaceGravityMetersPerSecondSquared = 9.80665;
inline constexpr double standardAtmosphericPressureMegapascals = 0.101325;
inline constexpr double pascalsPerMegapascal = 1.0e6;
inline constexpr double referenceFluidDensityKilogramsPerCubicMeter = 1'000.0;
inline constexpr double referenceFluidSurfaceTensionNewtonsPerMeter = 0.0728;
inline constexpr double referenceAmbientTemperatureKelvin = 293.15;

// Kozeny-Carman (Carman 1937) and parallel-plate cubic law (Snow 1969) geometric constants.
inline constexpr double kozenyCarmanSphericalConstant = 180.0;
inline constexpr double snowCubicLawDenominator = 12.0;

// Numerical representation bounds (documented per docs/architecture.md#numerical-findings):
// - minimumEffectiveSaturationForCapillaryHead prevents division-by-zero singularity in van Genuchten psi(Se -> 0+).
// - maximumCapillarySuctionHeadMeters bounds matric suction in completely dry grains to 1,000 m fluid head.
// - minimumSpanThicknessMeters and sliverMergeThicknessMeters avoid degenerate sub-millimeter RLE fragments.
inline constexpr double minimumEffectiveSaturationForCapillaryHead = 1.0e-4;
inline constexpr double maximumCapillarySuctionHeadMeters = 1'000.0;
inline constexpr double minimumSpanThicknessMeters = 1.0e-3;
inline constexpr double sliverMergeThicknessMeters = 5.0e-3;
inline constexpr double verticalContactToleranceMeters = 1.0e-4;
inline constexpr double minimumSolidMassKilogramsPerSquareMeter = 1.0e-6;
inline constexpr double minimumFluidVolumeDepthMeters = 1.0e-12;
inline constexpr double minimumDynamicViscosityPascalSeconds = 1.0e-6;
inline constexpr double maximumDynamicViscosityPascalSeconds = 1.0e12;
inline constexpr double minimumTemperatureKelvin = 1.0;
inline constexpr double maximumExponentMagnitude = 40.0;

// Fragmented talus state produced by detached overhang collapse or skeleton disintegration.
inline constexpr double defaultTalusPorosityFraction = 0.40;
inline constexpr double maximumPhysicalPorosityFraction = 0.95;
inline constexpr double minimumPhysicalPorosityFraction = 0.005;

// Darcy-Richards explicit flux relaxation cap (< 0.5 prevents two-cell oscillatory overshoot).
inline constexpr double maximumPairwiseEquilibriumTransferFraction = 0.45;
inline constexpr double minimumEquilibriumHeadGradientPerMeter = 1.0e-9;

// Structural mechanics and Bruthans stress-arching numerical constants.
inline constexpr double cantileverFlexuralStressCoefficient = 3.0;
inline constexpr double clampedBridgeFlexuralStressCoefficient = 0.5;
inline constexpr double rectangularBeamShearFactor = 1.5;
inline constexpr double maximumArchThrustReliefFraction = 0.85;
inline constexpr std::uint32_t defaultStressArchingIterationCount = 24U;
inline constexpr std::uint32_t defaultSupportDistanceIterationCount = 64U;

// Strict mass-conservation relative tolerance for step acceptance (rejects violating steps).
inline constexpr double defaultConservationRelativeTolerance = 1.0e-10;
inline constexpr double defaultConservationAbsoluteFloorKilograms = 1.0e-12;

} // namespace derivean::engine::stratifiedContinuum
