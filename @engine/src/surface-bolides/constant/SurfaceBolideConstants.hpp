#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceBolides {

// Local-scale Day-Time physical bolide population bounds [0.5 m, 12.0 m] -> ~8 m to ~180 m permanent craters.
// Modern Earth cumulative flux law log10(N(>D)) = 1.568 - 2.70 * log10(D) [yr^-1] from Brown et al. (2002),
// Nature 420, 294-296, modulated across deep time by the Neukum, Ivanov & Hartmann (2001) chronology factor.
inline constexpr double localBolideMinimumDiameterMeters = 0.5;
inline constexpr double localBolideMaximumDiameterMeters = 12.0;
inline constexpr double localBolideModernEarthCumulativeRateAtOneMeterPerYear = 36.982817978042; // 10^1.568
inline constexpr double localBolideCumulativeDiameterSlope = 2.70;
inline constexpr double localBolideDifferentialDiameterSlope = 3.70;

// Fixed deterministic absolute-time bucket width [s] ensuring strict dt-invariance across arbitrary substeps.
inline constexpr double localBolideTimeBucketSeconds = 600.0;
inline constexpr double localBolideDefaultForecastHorizonSeconds = 30.0 * 86'400.0;
inline constexpr double localBolideMaximumForecastSearchDays = 45.0;

// Live approach visibility, watch-impact jump lead time, HUD warning, and observer spatial simulation horizon.
inline constexpr double localBolideApproachVisibilitySeconds = 90.0;
inline constexpr double localBolideWatchLeadTimeSeconds = 30.0;
inline constexpr double localBolideMinimumMapForecastLeadSeconds = 10.0;
inline constexpr double localBolideHudWarningSeconds = 90.0;
inline constexpr double localBolideHudWarningRangeMeters = 50'000.0;
inline constexpr double activeBolideSimulationRangeMeters = 250'000.0;
inline constexpr double activeBolideAuthoritativeDetailRangeMeters = 4'000.0;
inline constexpr double localBolideMaximumEjectaLifetimeSeconds = 45.0;
inline constexpr double minimumBallisticEjectaFlightDurationSeconds = 1.1;
inline constexpr double maximumBallisticEjectaFlightDurationSeconds = 20.0;
inline constexpr double maximumBallisticEjectaDepositionRangeMeters = 360.0;
inline constexpr double maximumLiveBolideIntegrationStepSeconds = 0.25;
inline constexpr int maximumEjectaGranularReposeSteps = 4;
inline constexpr double localBolideVoxelMinimumEdgeMeters = 0.25;

// Strictly monotonic non-shrinking visual angular diameter envelope across space-to-ground approach:
// grows continuously from 0.0020 rad at >= 600 km to 0.0180 rad at <= 400 m (9x ratio) with zero sub-pixel
// vanish dip, converging seamlessly to exact physical diameter (visualScale = 1.0) on final touch.
inline constexpr double localBolideApproachNearReferenceDistanceMeters = 400.0;
inline constexpr double localBolideApproachFarReferenceDistanceMeters = 600'000.0;
inline constexpr double localBolideApproachFarMinimumAngularDiameterRadians = 0.0020;
inline constexpr double localBolideApproachAngularGrowthRatio = 9.0;

// Stefan-Boltzmann radiative cooling and Maxwell (1977) / Housen & Holsapple (2011) ejecta scaling constants.
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
inline constexpr double bolideSilicateRadiativeEmissivity = 0.90;
inline constexpr double bolideMetallicIronRadiativeEmissivity = 0.45;
inline constexpr double ejectaCouplingExponentMu = 0.55;
inline constexpr double ejectaMinimumLaunchSpeedMetersPerSecond = 8.0;
inline constexpr double ejectaMaximumLaunchSpeedMetersPerSecond = 160.0;
inline constexpr double craterFloorThermalCoolingBucketSeconds = 1.5;
inline constexpr double craterFloorVisibleIncandescenceThresholdKelvin = 580.0;
inline constexpr double craterFloorThermalInvalidationHysteresisKelvin = 40.0;

// Maxwell (1977) / Melosh (1989) gravity-regime crater excavation ramp: tau_exc = clamp(0.7 * sqrt(D_tc / g),
// 0.35, 1.40) s.
inline constexpr double craterExcavationMaxwellCoefficient = 0.70;
inline constexpr double craterExcavationMinimumDurationSeconds = 0.35;
inline constexpr double craterExcavationMaximumDurationSeconds = 1.40;
inline constexpr int craterExcavationQuantizedStepCount = 6;

// Bounded capacities for persistent craters, deposited 0.25 m columns, incoming wake voxels, and ballistic ejecta.
inline constexpr std::size_t incomingBolideWakeVoxelCount = 28U;
inline constexpr std::size_t maximumPersistentLiveBolideCraters = 256U;
inline constexpr std::size_t maximumActiveBallisticEjectaVoxels = 512U;
inline constexpr std::size_t maximumDepositedBolideVoxelColumns = 16'384U;
inline constexpr std::size_t maximumDepositedBolideVoxelPatches = 64U;
inline constexpr float maximumDepositedColumnHeightMeters = 64.0f;

} // namespace derivean::engine::surfaceBolides
