#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"

namespace derivean::simulation::columnErosion {

// Reference terrestrial surface gravity [m/s^2] normalizing fluvial stream power and wave-energy scaling.
inline constexpr double referenceSurfaceGravityMetersPerSecondSquared = 9.80665;

// Consolidated bedrock floor below which surficial fluvial and coastal erosion ceases [m] (matches columnAeolian).
inline constexpr double minimumErodibleSilicateCrustThicknessMeters = 500.0;
// Minimum elevation drop [m] to resolve a downslope river edge, suppressing floating-point ULP noise on flat spheres.
inline constexpr double minimumFluvialRoutingElevationDropMeters = 1.0e-3;

// Whipple & Tucker (1999) JGR Solid Earth 104(B8) 17661-17674 stream-power detachment constants (m = 0.5, n = 1.0):
//   E = K_eff * (Q / Q_reference)^0.5 * S, giving exact mesh-spacing invariance across L4/L5/L6 grids and realistic
//   ~50-150 m/Myr highland rock denudation (~8-25 m/Myr Airy elevation incision).
inline constexpr double fluvialReferenceDischargeCubicMetersPerSecond = 1'000.0;
inline constexpr double fluvialReferenceErodibilityMetersPerSecond = 1.5e-10;
inline constexpr double fluvialCriticalStreamPowerThreshold = 0.0018;
inline constexpr double fluvialBrittleDamageErodibilityGain = 1.5;
inline constexpr double fluvialRegolithErodibilityGain = 0.8;
inline constexpr double fluvialCratonicKeelResistanceScaleMeters = 100'000.0;
inline constexpr double fluvialCratonicKeelResistanceGain = 2.5;
inline constexpr double fluvialFrozenRunoffLowerTemperatureKelvin = 263.15;
inline constexpr double fluvialFrozenRunoffUpperTemperatureKelvin = 273.15;
inline constexpr double maximumFluvialDonorCrustFractionPerSubstep = 0.15;

// Davy & Lague (2009) JGR Earth Surface 114 F03007 & Yuan et al. (2019) JGR Earth Surface 124(6) 1346-1365
// coupled erosion-deposition dimensionless transport-capacity closure:
//   alpha = G_fluvial * (A * r_reference / max(Q, A * r_floor)) * (S_deposition / (S + S_deposition)),
//   f_deposition = alpha / (1 + alpha).
inline constexpr double fluvialDimensionlessDepositionCoefficient = 2.0;
inline constexpr double fluvialDepositionReferenceRunoffMetersPerSecond = 0.30 / chronology::secondsPerJulianYear;
inline constexpr double fluvialDepositionMinimumRunoffFloorMetersPerSecond = 0.005 / chronology::secondsPerJulianYear;
inline constexpr double fluvialDepositionTransitionSlopeGradient = 0.0025;

// Prograding river-mouth delta & submarine-fan shelf split (60% retained on river-mouth column, 40% distributed
// conservatively across deeper or equal adjacent submerged shelf columns with exact remainder on the mouth column).
inline constexpr double coastalDeltaAdjacentShelfSplitFraction = 0.40;
inline constexpr double coastalDeltaShelfDepthWeightScaleMeters = 1'000.0;

// Sunamura (1992) rocky sea-cliff retreat, Anderson, Densmore & Ellis (1999) Basin Research 11(1) 7-19 bathymetric
// shelf wave dissipation, and Ashton, Murray & Arnoult (2001) Nature 414 296-300 directional wave-energy sculpting.
inline constexpr double coastalWaveSeawaterDensityKilogramsPerCubicMeter =
    columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double coastalWavePowerThresholdWattsPerMeter = 1'000.0;
inline constexpr double coastalReferenceWavePowerWattsPerMeter = 25'000.0;
inline constexpr double coastalReferenceCliffRetreatSpeedMetersPerSecond = 4.0e-3 / chronology::secondsPerJulianYear;
inline constexpr double coastalMinimumWindwardIncidenceFactor = 0.15;
inline constexpr double coastalDirectWindwardIncidenceGain = 0.85;
inline constexpr double coastalShelfShoalingLowerDepthMeters = 5.0;
inline constexpr double coastalShelfShoalingUpperDepthMeters = 350.0;
inline constexpr double coastalIntactRockWeaknessBase = 0.25;
inline constexpr double coastalCellBrittleDamageWeaknessGain = 2.2;
inline constexpr double coastalEdgeBrittleDamageWeaknessGain = 2.8;
inline constexpr double coastalFabricWeaknessBase = 0.55;
inline constexpr double coastalFabricWeaknessGain = 0.45;
inline constexpr double coastalFabricWeaknessLowerBound = -0.5;
inline constexpr double coastalFabricWeaknessUpperBound = 0.6;
inline constexpr double coastalCratonicKeelResistanceScaleMeters = 100'000.0;
inline constexpr double coastalCratonicKeelResistanceGain = 2.5;
inline constexpr double coastalOpenExposureBaseFactor = 0.65;
inline constexpr double coastalOpenExposureGain = 0.70;
inline constexpr double coastalFreeboardDampingScaleMeters = 1'500.0;
inline constexpr double coastalCliffSubsurfaceOffsetMeters = 500.0;
inline constexpr double coastalMinimumCliffHeightMeters = 200.0;
inline constexpr double coastalMaximumCliffHeightMeters = 4'000.0;
inline constexpr double maximumCoastalDonorCrustFractionPerSubstep = 0.12;

// Ferrario et al. (2014, Nature Communications 5, 3794; docs/credits.md) hydrodynamic coral-reef wave-power
// attenuation across shallow reef crests and flats (0 < waterDepth <= 40 m): up to 80% wave-power reduction
// (1 / (1 + 4.0) = 0.20 transmitted wave power behind mature barrier reefs).
inline constexpr double coastalReefAttenuationFullDepthMeters = 25.0;
inline constexpr double coastalReefAttenuationCutoffDepthMeters = 40.0;
inline constexpr double coastalReefMinimumThicknessMeters = 0.5;
inline constexpr double coastalReefFullAttenuationThicknessMeters = 12.0;
inline constexpr double coastalReefMaximumWavePowerDampingGain = 4.0;

} // namespace derivean::simulation::columnErosion
