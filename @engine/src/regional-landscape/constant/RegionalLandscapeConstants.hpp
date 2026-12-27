#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

// Regional cubed-sphere tile geometry (Putman & Lin 2007, J. Comput. Phys. 227:55-78, Section 3.1; docs/credits.md).
inline constexpr std::uint32_t regionalCubeFaceCount = 6U;
inline constexpr std::uint32_t regionalTileCoreCells = 160U;
inline constexpr std::uint32_t regionalTileApronCells = 32U;
inline constexpr std::uint32_t regionalTileGridSide = regionalTileCoreCells + 2U * regionalTileApronCells;
inline constexpr std::uint32_t regionalTileNodeCount = regionalTileGridSide * regionalTileGridSide;
inline constexpr std::uint32_t regionalTileSeamBlendHalfCells = 10U;
inline constexpr double regionalTileSeamBlendHalfFraction =
    static_cast<double>(regionalTileSeamBlendHalfCells) / static_cast<double>(regionalTileCoreCells);
inline constexpr std::uint32_t regionalTileOuterRelaxationCells = 4U;
inline constexpr std::uint32_t regionalEarlyOutProbeSide = 9U;

// Planet-radius scaling anchored to Earth (R = 6,371 km -> 128 tiles/face -> 78.2 km core, 488.6 m node spacing).
inline constexpr double referenceEarthRadiusMeters = 6'371'000.0;
inline constexpr double minimumRegionalPlanetRadiusMeters = 10'000.0;
inline constexpr std::uint32_t referenceEarthTilesPerCubeFace = 128U;
inline constexpr std::uint32_t minimumTilesPerCubeFace = 16U;
inline constexpr std::uint32_t maximumTilesPerCubeFace = 256U;
inline constexpr double minimumCubeFaceAxisAlignment = 0.35;

// Filter-width attenuation: exact weight 1.0 for zoom 5-12 & surface queries (<= 3.5 km), exact 0.0 for whole-globe
// orbital renders (>= 7.5 km) without solving tiles.
inline constexpr double filterWidthAttenuationStartMeters = 3'500.0;
inline constexpr double filterWidthAttenuationEndMeters = 7'500.0;

// Abyssal ocean & molten crust early-out thresholds (exact uniformZero skipping).
inline constexpr double abyssalOceanSkipDepthMeters = 600.0;
inline constexpr double moltenTemperatureLowerKelvin = 950.0;
inline constexpr double moltenTemperatureUpperKelvin = 1'100.0;
inline constexpr double moltenLiquidLowerFraction = 0.01;
inline constexpr double moltenLiquidUpperFraction = 0.05;

// Bounded cache defaults sized so zoom-16 contour views fit without LRU thrashing.
inline constexpr std::size_t defaultMaximumCachedActiveTiles = 384U;
inline constexpr std::size_t maximumCachedUniformZeroTiles = 4'096U;

// Implicit O(N) FastScape stream-power + Freeman (1991) MFD parameters (Braun & Willett 2013, Geomorphology
// 180-181:170-179, DOI 10.1016/j.geomorph.2012.10.008; Freeman 1991, Computers & Geosciences 17(3):413-422,
// DOI 10.1016/0098-3004(91)90048-I; Whipple & Tucker 1999, JGR Solid Earth 104(B8):17661-17674).
// 6 steps x 80 kyr with causal celerity cap <= 1.35 cells/step strictly bounds the hyperbolic domain of dependence
// inside the 22-cell apron margin outside the blend zone, eliminating tile-perimeter wall artifacts.
inline constexpr std::uint32_t landscapeEvolutionStepCount = 6U;
inline constexpr std::uint32_t hillslopeDiffusionSubstepCount = 1U;
inline constexpr double streamPowerAreaExponent = 0.5;
inline constexpr double streamPowerSlopeExponent = 1.0;
inline constexpr double multipleFlowDirectionSlopeExponent = 1.25;
inline constexpr double evolutionStepDurationYears = 80'000.0;
inline constexpr double referenceBedrockErodibilityPerYear = 4.6e-6;
inline constexpr double channelInitiationAreaCellThreshold = 1.4;
inline constexpr double saturatedIncisionDrainageAreaCells = 48.0;
inline constexpr double maximumCausalImplicitStepCoefficient = 1.35;
inline constexpr double referencePrecipitationMetersPerSecond = 2.5e-8; // ~0.79 m/yr temperate continental baseline
inline constexpr double maximumClimateRunoffMultiplier = 3.0;
inline constexpr double minimumEffectiveSlopeGradient = 1.0e-4;

// Coastal & glacial lowstand base levels so fluvial rias, headlands, and glacial fjords dissect the coastal shelf.
inline constexpr double coastalShelfEvolutionDepthMeters = 240.0;
inline constexpr double fluvialCoastalLowstandDepthMeters = 90.0;
inline constexpr double glacialFjordLowstandDepthMeters = 220.0;

// Alluvial sediment transport & deposition parameters (Yuan et al. 2019, JGR Earth Surface 124:1346-1365;
// Davy & Lague 2009, JGR Earth Surface 114:F03006).
inline constexpr double sedimentTransportCapacityCoefficient = 2.2e-4;
inline constexpr double alluvialDepositionFraction = 0.45;
inline constexpr double lakeDepositionFraction = 0.25;
inline constexpr double alluviumErodibilityBoostMultiplier = 2.4;

// Glacial trough abrasion parameters (Harbor 1992, GSA Bulletin 104:1364-1375).
inline constexpr double glacialErodibilityMultiplier = 1.65;
inline constexpr double glacialParabolicWideningFraction = 0.10;
inline constexpr double glacialMinimumTroughCellCount = 18.0;

// Nonlinear hillslope diffusion, biotic soil creep & dry gravitational mass wasting
// (Roering, Kirchner & Dietrich 1999, Water Resources Research 35(3):853-870, DOI 10.1029/1998WR900090;
// Gabet, Reichman & Seabloom 2003, Annu. Rev. Earth Planet. Sci. 31:249-273).
inline constexpr double soilCriticalHillslopeGradient = 0.55;
inline constexpr double bedrockCriticalHillslopeGradient = 1.35;
inline constexpr double dryMassWastingCriticalSlopeGradient = 0.82;
inline constexpr double maximumNonlinearSlopeRatioSquared = 0.88;
inline constexpr double bedrockBaseDiffusivitySquareMetersPerYear = 0.0045;
inline constexpr double soilBioticDiffusivitySquareMetersPerYear = 0.042;
inline constexpr double dryMassWastingDiffusivitySquareMetersPerYear = 0.032;
inline constexpr double maximumStableExplicitDiffusionNumber = 0.14;
inline constexpr double talusProductionCriticalSlopeFraction = 0.72;

// Priority-Flood pit-filling epsilon (Barnes, Lehman & Mulla 2014, Computers & Geosciences 62:117-127,
// DOI 10.1016/j.cageo.2013.04.024).
inline constexpr float priorityFloodSpillSlopeIncrementMeters = 1.0e-3f;

// 3D differential lithology, global world-space doubly-plunging massifs, fault valleys & sparse igneous dikes.
inline constexpr double faultLatticeSpacingMeters = 11'500.0;
inline constexpr double faultSupportRadiusMeters = 14'500.0;
inline constexpr double faultDamageHalfWidthMeters = 1'350.0;
inline constexpr double faultAlongStrikeHalfLengthMeters = 13'000.0;
inline constexpr double maximumFaultErodibilityMultiplier = 2.4;
inline constexpr double maximumFaultTroughDepthMeters = 140.0;
inline constexpr double foldHingeLatticeSpacingMeters = 24'000.0;
inline constexpr double foldHingeSupportRadiusMeters = 28'000.0;
inline constexpr double foldStratigraphicWavelengthMeters = 13'000.0;
inline constexpr double maximumFoldDipDegrees = 34.0;
inline constexpr double maximumOrogenicFoldReliefMeters = 560.0;
inline constexpr double maximumSecondarySpurReliefMeters = 300.0;
inline constexpr double igneousDikeLatticeSpacingMeters = 19'000.0;
inline constexpr double igneousDikeSupportRadiusMeters = 21'000.0;
inline constexpr double igneousDikeHalfWidthMeters = 750.0;
inline constexpr double igneousNeckRadiusMeters = 1'150.0;
inline constexpr double igneousIntrusionErodibilityMultiplier = 0.40;
inline constexpr double maximumIgneousDikeReliefMeters = 105.0;
inline constexpr double maximumVegetationErodibilityReduction = 0.42;

// Tiny deterministic world-space 3D initial symmetry-breaking seed (strictly <= 0.80 m, gated to active terrain only).
inline constexpr double maximumInitialSymmetryBreakerMeters = 0.75;
inline constexpr std::uint64_t defaultRegionalLandscapeSeed = 0x524547494F4E414CULL;
inline constexpr std::uint64_t symmetryBreakerSeedSalt = 0x9E3779B97F4A7C15ULL;
inline constexpr std::uint64_t faultLatticeSeedSalt = 0xD6E8FEB86659FD93ULL;
inline constexpr std::uint64_t foldLatticeSeedSalt = 0xA24BAED4963EE407ULL;
inline constexpr std::uint64_t dikeLatticeSeedSalt = 0x517CC1B727220A95ULL;

} // namespace derivean::engine::regionalLandscape
