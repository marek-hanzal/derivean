#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer::glacialVolcanic {

// Physical scales and deterministic salts for sparse constructive mafic shields, calderas, arc stratovolcanoes, and
// lithospheric flexural moats (Grosse et al. 2009; Rowland & Garbeil 2000; Watts 2001; docs/credits.md).
inline constexpr std::uint64_t defaultSeed = 0x474C4143564F4C43ULL;
inline constexpr std::uint64_t maficShieldLatticeSeedSalt = 0xD41E8A72B60C5966ULL;
inline constexpr std::uint64_t maficAttributeHashSalt = 0x71E4B93C28A5D611ULL;
inline constexpr std::uint64_t maficButtressNoiseSeedSalt = 0x3D91F62A84C7E522ULL;
inline constexpr std::uint64_t maficRibNoiseSeedSalt = 0x9B47C2E13A8D6077ULL;
inline constexpr std::uint64_t felsicConeLatticeSeedSalt = 0xE72C59B41F83A188ULL;
inline constexpr std::uint64_t felsicAttributeHashSalt = 0xA853C1E947B26D33ULL;
inline constexpr std::uint64_t felsicButtressNoiseSeedSalt = 0x5E28A7D193F4C844ULL;
inline constexpr std::uint64_t felsicBarrancoNoiseSeedSalt = 0x4C8A3F6E29D1B299ULL;
inline constexpr std::uint64_t volcanicDetailHashSalt = 0x9E3779B97F4A7C15ULL;

// Solid-crust thermal and melt guards matching coastal/regional stages.
inline constexpr double moltenTemperatureLowerKelvin = 950.0;
inline constexpr double moltenTemperatureUpperKelvin = 1'100.0;
inline constexpr double moltenLiquidLowerFraction = 0.01;
inline constexpr double moltenLiquidUpperFraction = 0.05;

// Shell-projected 3D lattice guarantee: jitter in [0.25, 0.75], shell half-thickness 0.45 * L => every center outside
// the 3x3x3 stencil lies >= 0.80 * L away; compact support <= 0.76 * L guarantees global C^2 continuity everywhere.
inline constexpr double latticeJitterMinimum = 0.25;
inline constexpr double latticeJitterSpan = 0.50;
inline constexpr double latticeShellHalfThicknessRatio = 0.45;
inline constexpr double latticeMaximumSupportRadiusRatio = 0.76;

// Sparse macro-spaced active volcanic complexes with tectonic strike elongation & gravitational sector collapse
// (Karátson et al. 1999; Grosse et al. 2009; Rowland & Garbeil 2000; docs/credits.md).
inline constexpr double volcanicOccupancyFadeWidth = 0.04;
inline constexpr double volcanicStrikeCoherenceLowerThreshold = 0.15;
inline constexpr double volcanicStrikeCoherenceUpperThreshold = 0.75;
inline constexpr double volcanicDownhillSlopeLowerGradient = 0.004;
inline constexpr double volcanicDownhillSlopeUpperGradient = 0.014;
inline constexpr double volcanicBreachAlignmentLowerCosine = 0.32;
inline constexpr double volcanicBreachAlignmentUpperCosine = 0.88;

// Constructive mafic basaltic shield volcanoes & collapsed flat-floored summit calderas (Hawaii / Iceland).
inline constexpr double maficShieldThicknessLowerMeters = 200.0;
inline constexpr double maficShieldThicknessUpperMeters = 1'000.0;
inline constexpr double maficShieldLatticeSpacingMeters = 95'000.0;
inline constexpr double maficShieldBaseOccupancyProbability = 0.16;
inline constexpr double maficShieldAdditionalOccupancyProbability = 0.12;
inline constexpr double maficShieldMinimumRadiusRatio = 0.19;
inline constexpr double maficShieldRadiusRatioSpan = 0.09;
inline constexpr double maficShieldMinimumAspectRatio = 1.32;
inline constexpr double maficShieldAspectRatioSpan = 0.43;
inline constexpr double maficShieldMinimumHeightMeters = 140.0;
inline constexpr double maficShieldMaximumHeightMeters = 680.0;
inline constexpr double maficShieldHeightThicknessRatio = 0.22;
inline constexpr double maficCalderaMinimumRadiusMeters = 1'400.0;
inline constexpr double maficCalderaRadiusSpanMeters = 1'400.0;
inline constexpr double maficCalderaBaseDropMeters = 45.0;
inline constexpr double maficCalderaAdditionalDropMeters = 85.0;
inline constexpr double maficButtressAmplitudeFraction = 0.22;
inline constexpr double maficButtressAngularFrequency = 2.1;
inline constexpr double maficRadialRibAmplitudeFraction = 0.055;
inline constexpr double maficRadialRibAngularFrequency = 5.5;
inline constexpr double maficSectorCollapseMinimumDepthFraction = 0.14;
inline constexpr double maficSectorCollapseDepthFractionSpan = 0.22;
inline constexpr double maficCenterRegularizationMeters = 260.0;
// Lithospheric flexural moat compensation balancing mafic shield volume over [0, 2.0 * R] (<= 0.741 * L < 0.76 * L).
inline constexpr double maficFlexuralMoatRadiusScale = 2.0;
inline constexpr double maficFlexuralMoatVolumeBalanceCoefficient = 0.85;

// Constructive felsic/andesitic arc stratovolcanoes, sector-collapse amphitheaters, radial barrancos & craters.
inline constexpr double felsicConeThicknessLowerMeters = 250.0;
inline constexpr double felsicConeThicknessUpperMeters = 1'200.0;
inline constexpr double felsicConeLatticeSpacingMeters = 72'000.0;
inline constexpr double felsicConeBaseOccupancyProbability = 0.18;
inline constexpr double felsicConeAdditionalOccupancyProbability = 0.14;
inline constexpr double felsicConeMinimumRadiusRatio = 0.13;
inline constexpr double felsicConeRadiusRatioSpan = 0.07;
inline constexpr double felsicConeMinimumAspectRatio = 1.30;
inline constexpr double felsicConeAspectRatioSpan = 0.45;
inline constexpr double felsicConeBaseProminenceMeters = 240.0;
inline constexpr double felsicConeAdditionalProminenceMeters = 620.0;
inline constexpr double felsicConeThicknessSaturationMeters = 2'600.0;
inline constexpr double felsicConeExponentialDecay = 2.65;
inline constexpr double felsicConeExponent = 1.15;
inline constexpr double felsicCraterMinimumRadiusMeters = 320.0;
inline constexpr double felsicCraterRadiusSpanMeters = 280.0;
inline constexpr double felsicCraterDepthFraction = 0.085;
inline constexpr double felsicButtressAmplitudeFraction = 0.28;
inline constexpr double felsicButtressAngularFrequency = 2.3;
inline constexpr double felsicBarrancoDepthFraction = 0.065;
inline constexpr double felsicBarrancoAngularFrequency = 7.5;
inline constexpr double felsicSectorCollapseMinimumDepthFraction = 0.24;
inline constexpr double felsicSectorCollapseDepthFractionSpan = 0.34;
inline constexpr double felsicCenterRegularizationMeters = 160.0;
// Lithospheric flexural moat compensation balancing stratovolcano volume over [0, 2.5 * R] (<= 0.662 * L < 0.76 * L).
inline constexpr double felsicFlexuralMoatRadiusScale = 2.5;
inline constexpr double felsicFlexuralMoatVolumeBalanceCoefficient = 0.177;

} // namespace derivean::engine::surfaceExplorer::glacialVolcanic
