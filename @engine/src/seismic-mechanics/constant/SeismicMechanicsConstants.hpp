#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::seismicMechanics {

// Elastic crust Poisson's ratio for crystalline silicate rock (Christensen 1996, JGR 101, 3139-3156):
// shearModulus = 0.6 * bulkModulus, lameFirstParameter = 0.6 * bulkModulus, vR / vS = 0.9194 (Achenbach 1973).
inline constexpr double silicateCrustPoissonRatio = 0.25;
inline constexpr double silicateShearToBulkModulusRatio = 0.60;
inline constexpr double silicateLameToBulkModulusRatio = 0.60;
inline constexpr double rayleighToShearWaveSpeedRatio = 0.9194;

// Default fallback elastic properties (basaltic crust) when authoritative EOS lookup is unavailable.
inline constexpr double fallbackCrustDensityKilogramsPerCubicMeter = 2950.0;
inline constexpr double fallbackCrustBulkModulusPascals = 6.5e10;
inline constexpr double fallbackCrustInternalFrictionCoefficient = 0.72;
inline constexpr double fallbackCrustCohesionPascals = 8.0e6;

// Kanamori (1977, JGR 82, 2981-2987) moment magnitude relation: Mw = (2/3) * (log10(M0) - 9.1).
inline constexpr double kanamoriMomentLogOffset = 9.1;
inline constexpr double kanamoriMagnitudeScaleFactor = 2.0 / 3.0;
inline constexpr double kanamoriInverseMagnitudeScaleFactor = 1.5;

// Empirical hypervelocity impact seismic coupling efficiency (Schultz & Gault 1975; Teanby & Wookey 2011;
// Daubar et al. 2018): radiated seismic energy Es = etaSeismic * kineticEnergyJoules, and Hanks & Kanamori (1979)
// radiated energy to seismic moment conversion M0 = (2 * mu / stressDrop) * Es ~= 2e4 * Es.
inline constexpr double bolideSeismicEfficiencyFactor = 1.0e-4;
inline constexpr double seismicEnergyToMomentRatio = 2.0e4;

// Anelastic quality factors for crustal P, S, and Rayleigh waves.
inline constexpr double defaultPrimaryWaveQualityFactor = 450.0;
inline constexpr double defaultShearWaveQualityFactor = 220.0;
inline constexpr double defaultRayleighWaveQualityFactor = 140.0;

// Tectonic seismic scheduling horizon, deterministic bucket width, and seismogenic brittle lid thickness [m].
inline constexpr double tectonicSeismicTimeBucketSeconds = 60.0;
inline constexpr double tectonicSeismicObserverRangeMeters = 250'000.0;
inline constexpr double tectonicSeismicNearFieldTriggerRangeMeters = 4'500.0;
inline constexpr double seismogenicBrittleCrustThicknessMeters = 12'000.0;
inline constexpr double minimumSeismicStrainRatePerSecond = 1.0e-18;
inline constexpr double minimumScheduledTectonicMomentMagnitude = 3.2;
inline constexpr double maximumScheduledTectonicMomentMagnitude = 7.6;
// Exact truncated Gutenberg-Richter lower uniform bound u_min = 10^(-b * (M_max - M_min)) = 10^(-4.4) so Mw = 7.6
// is genuinely reachable across [3.2, 7.6] with zero artificial point-mass truncation at Mw = 7.2.
inline constexpr double minimumMagnitudeUniformTailProbability = 3.981071705534973e-5;
inline constexpr double gutenbergRichterDefaultSlopeValue = 1.0;
// Hoek-Brown / Jibson (2011) weathered outcrop cliff-lip cohesion scale relative to laboratory intact rock cohesion.
inline constexpr double newmarkOutcropCliffCohesionScale = 0.0025;

// Maximum fault-zone magma conduit throat catchment area [m^2] transferable through a single local seismic fissure.
inline constexpr double maximumFissureMeltCatchmentAreaSquareMeters = 256.0;

// Brittle ground fissuring and Newmark (1965, Geotechnique 15, 139-160) sliding-block rockfall thresholds.
inline constexpr double fissureBrittleFailureStressDropPascals = 1.8e6;
inline constexpr double fissureMinimumPeakGroundAccelerationMetersPerSecondSquared = 1.6;
inline constexpr double fissureThermalCoolingBucketSeconds = 1.5;
inline constexpr double fissureVisibleIncandescenceThresholdKelvin = 580.0;
inline constexpr double fissureThermalInvalidationHysteresisKelvin = 40.0;
inline constexpr double newmarkMinimumCliffSlopeDegrees = 32.0;
inline constexpr double newmarkGranularReposeMaximumAngleDegrees = 36.0;
inline constexpr double newmarkRockfallVoxelMinimumEdgeMeters = 0.25;
inline constexpr double newmarkMinimumCliffReliefMeters = 2.0;
inline constexpr double newmarkRockfallMinimumFlightDurationSeconds = 0.85;
inline constexpr double newmarkRockfallMaximumFlightDurationSeconds = 12.0;

// Atmospheric dust suspension gas-drag normalization: full turbulent suspension by 0.15 bar (~15 kPa); below
// minimumAtmosphericDustSuspensionFactor (0.01 => ~1.5 mbar, sub-millibar ballistic settling), rockfall and dry
// fissure fines settle ballistically without forming a suspended dust plume.
inline constexpr double fullAtmosphericDustSuspensionPressureScale = 0.15;
inline constexpr double minimumAtmosphericDustSuspensionFactor = 0.01;

// Transient in-flight live-physics caps and persistent paged-history page sizes (no artificial history caps).
inline constexpr std::size_t maximumActiveSeismicWaves = 24U;
inline constexpr std::size_t maximumActiveRockfallBoulders = 256U;
inline constexpr std::size_t maximumActiveVolumetricPlumes = 16U;
inline constexpr std::size_t seismicFissureHistoryRecordsPerPage = 64U;
inline constexpr std::size_t seismicRockfallCarveHistoryRecordsPerPage = 64U;
inline constexpr std::size_t seismicProcessedEventHistoryRecordsPerPage = 512U;
inline constexpr std::size_t seismicCatchUpRegionHistoryRecordsPerPage = 64U;

} // namespace derivean::engine::seismicMechanics
