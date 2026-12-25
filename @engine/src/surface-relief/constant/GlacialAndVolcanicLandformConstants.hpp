#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer::glacialVolcanic {

// Physical scales and deterministic salts for alpine glacial cirques, arêtes, pyramidal horns, drowned coastal fjords,
// deglaciated hummocky moraines (Brozovic et al. 1997; MacGregor et al. 2000; Barr & Spagnolo 2015; Cuffey & Paterson
// 2010), and constructive volcanic shields, calderas & stratovolcanoes (Grosse et al. 2009; Rowland & Garbeil 2000;
// docs/credits.md).
inline constexpr std::uint64_t defaultSeed = 0x474C4143564F4C43ULL;
inline constexpr std::uint64_t cirqueLatticeSeedSalt = 0x51A7E29B4D0C3F11ULL;
inline constexpr std::uint64_t fjordChannelSeedSalt = 0x8C3D19A4E27F6B22ULL;
inline constexpr std::uint64_t fjordWarpSeedSalt = 0x39B5F1C80E4A2D33ULL;
inline constexpr std::uint64_t moraineCoarseSeedSalt = 0x6F12A8D3C5B94E44ULL;
inline constexpr std::uint64_t moraineFineSeedSalt = 0x2A7E94C18B5D3F55ULL;
inline constexpr std::uint64_t maficShieldLatticeSeedSalt = 0xD41E8A72B60C5966ULL;
inline constexpr std::uint64_t maficRibNoiseSeedSalt = 0x9B47C2E13A8D6077ULL;
inline constexpr std::uint64_t felsicConeLatticeSeedSalt = 0xE72C59B41F83A188ULL;
inline constexpr std::uint64_t felsicBarrancoNoiseSeedSalt = 0x4C8A3F6E29D1B299ULL;

// Solid-crust thermal and melt guards matching tectonic/fluvial/coastal stages.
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

// Alpine cirques, knife-edge arêtes, pyramidal horns, and Equilibrium Line Altitude (T_local == 270 K).
inline constexpr double equilibriumLineTemperatureKelvin = 270.0;
inline constexpr double fallbackEnvironmentalLapseRateKelvinPerMeter = 0.0065;
inline constexpr double glacialErosionActivationLowerMeters = 15.0;
inline constexpr double glacialErosionActivationUpperMeters = 220.0;
inline constexpr double cirqueAlpineSlopeLowerGradient = 0.010;
inline constexpr double cirqueAlpineSlopeUpperGradient = 0.028;
inline constexpr double cirqueAlpineElevationLowerMeters = 900.0;
inline constexpr double cirqueAlpineElevationUpperMeters = 2'200.0;
inline constexpr double cirqueLatticeSpacingMeters = 2'600.0;
inline constexpr double cirqueSupportRadiusMeters = cirqueLatticeSpacingMeters * latticeMaximumSupportRadiusRatio;
inline constexpr double cirqueBaseBowlDepthMeters = 120.0;
inline constexpr double cirqueAdditionalBowlDepthMeters = 220.0;
inline constexpr double cirqueTarnOverdeepeningMeters = 42.0;
inline constexpr double areteCrestBaseLiftMeters = 45.0;
inline constexpr double areteCrestAdditionalLiftMeters = 55.0;
inline constexpr double pyramidalHornBaseProminenceMeters = 120.0;
inline constexpr double pyramidalHornAdditionalProminenceMeters = 160.0;
inline constexpr double cirqueCenterRegularizationMeters = 140.0;

// Drowned coastal fjords (-120..-420 m below sea level) and submerged terminal moraine sill (5-15 km offshore).
inline constexpr double fjordGlacialErosionLowerMeters = 80.0;
inline constexpr double fjordGlacialErosionUpperMeters = 450.0;
inline constexpr double fjordBaseSubmergedDepthMeters = 120.0;
inline constexpr double fjordAdditionalSubmergedDepthMeters = 300.0;
inline constexpr double fjordChannelWavelengthMeters = 6'400.0;
inline constexpr double fjordChannelInverseWavelengthMeters = 1.0 / fjordChannelWavelengthMeters;
inline constexpr double fjordWarpWavelengthMeters = 9'200.0;
inline constexpr double fjordWarpInverseWavelengthMeters = 1.0 / fjordWarpWavelengthMeters;
inline constexpr double fjordWarpAmplitudeMeters = 1'250.0;
inline constexpr double fjordAlongFlowFilterRatio = 0.55;
inline constexpr double fjordChannelCreaseFloor = 0.015;
inline constexpr double fjordChannelInverseHalfWidth = 1.0 / 0.24;
inline constexpr double fjordTerminalSillPeakHeightMeters = 95.0;

// Deglaciated gentle-slope hummocky moraines (8-22 m undulations).
inline constexpr double moraineGlacialErosionLowerMeters = 20.0;
inline constexpr double moraineGlacialErosionUpperMeters = 180.0;
inline constexpr double moraineGentleSlopeLowerGradient = 0.09;
inline constexpr double moraineGentleSlopeUpperGradient = 0.20;
inline constexpr double moraineCoarseInverseWavelengthMeters = 1.0 / 420.0;
inline constexpr double moraineFineInverseWavelengthMeters = 1.0 / 135.0;
inline constexpr double moraineBaseHalfAmplitudeMeters = 4.0;
inline constexpr double moraineAdditionalHalfAmplitudeMeters = 7.0;

// Constructive mafic basaltic shield volcanoes & collapsed flat-floored summit calderas (Hawaii / Iceland).
inline constexpr double maficShieldThicknessLowerMeters = 150.0;
inline constexpr double maficShieldThicknessUpperMeters = 900.0;
inline constexpr double maficShieldLatticeSpacingMeters = 25'000.0;
inline constexpr double maficShieldMinimumRadiusRatio = 0.44;
inline constexpr double maficShieldRadiusRatioSpan = 0.22;
inline constexpr double maficShieldMinimumHeightMeters = 260.0;
inline constexpr double maficShieldMaximumHeightMeters = 2'100.0;
inline constexpr double maficShieldHeightThicknessRatio = 0.52;
inline constexpr double maficCalderaMinimumRadiusMeters = 900.0;
inline constexpr double maficCalderaRadiusSpanMeters = 700.0;
inline constexpr double maficCalderaBaseDropMeters = 80.0;
inline constexpr double maficCalderaAdditionalDropMeters = 160.0;
inline constexpr double maficRadialRibAmplitudeFraction = 0.055;
inline constexpr double maficRadialRibAngularFrequency = 5.5;
inline constexpr double maficCenterRegularizationMeters = 180.0;

// Constructive felsic/andesitic arc stratovolcanoes, radial barranco gullies & summit craters (Fuji / Andes).
inline constexpr double felsicConeThicknessLowerMeters = 120.0;
inline constexpr double felsicConeThicknessUpperMeters = 700.0;
inline constexpr double felsicConeLatticeSpacingMeters = 17'000.0;
inline constexpr double felsicConeMinimumRadiusRatio = 0.22;
inline constexpr double felsicConeRadiusRatioSpan = 0.13;
inline constexpr double felsicConeBaseProminenceMeters = 350.0;
inline constexpr double felsicConeAdditionalProminenceMeters = 1'250.0;
inline constexpr double felsicConeThicknessSaturationMeters = 2'400.0;
inline constexpr double felsicConeExponentialDecay = 2.55;
inline constexpr double felsicConeExponent = 1.15;
inline constexpr double felsicCraterMinimumRadiusMeters = 220.0;
inline constexpr double felsicCraterRadiusSpanMeters = 180.0;
inline constexpr double felsicCraterDepthFraction = 0.085;
inline constexpr double felsicBarrancoDepthFraction = 0.065;
inline constexpr double felsicBarrancoAngularFrequency = 7.5;
inline constexpr double felsicCenterRegularizationMeters = 135.0;

} // namespace derivean::engine::surfaceExplorer::glacialVolcanic
