#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceBolides {

// Local-scale Day-Time physical bolide population bounds [0.5 m, 2.2 km], meeting the explicit macro stream
// seamlessly at minimumExplicitBolideDiameterMeters with ZERO 12-220 m gap or flux cliff.
// Driven by the single continuous Brown et al. (2002) x Neukum, Ivanov & Hartmann (2001) flux law in
// simulation::crustalImpacts.
inline constexpr double localBolideMinimumDiameterMeters = 0.5;
inline constexpr double localBolideMaximumDiameterMeters =
    simulation::crustalImpacts::minimumExplicitBolideDiameterMeters;
inline constexpr double localBolideModernEarthCumulativeRateAtOneMeterPerYear =
    simulation::crustalImpacts::brownModernEarthCumulativeRateAtOneMeterPerYear;
inline constexpr double localBolideCumulativeDiameterSlope = simulation::crustalImpacts::bolideDiameterCumulativeSlope;
inline constexpr double localBolideDifferentialDiameterSlope =
    simulation::crustalImpacts::bolideDiameterDifferentialSlope;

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

// Stefan-Boltzmann radiative cooling, conductive thermal diffusivity (Turcotte & Schubert 2014), and Maxwell (1977)
// / Housen & Holsapple (2011) ejecta scaling constants.
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth =
    simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
inline constexpr double silicateThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
inline constexpr double bolideSilicateRadiativeEmissivity = 0.90;
inline constexpr double bolideMetallicIronRadiativeEmissivity = 0.45;
inline constexpr double ejectaCouplingExponentMu = 0.55;
inline constexpr double ejectaMinimumLaunchSpeedMetersPerSecond = 6.0;
inline constexpr double ejectaMaximumLaunchSpeedMetersPerSecond = 45.0;
inline constexpr double ejectaCurtainMinimumDelayDurationSeconds = 0.40;
inline constexpr double ejectaCurtainMaximumDelayDurationSeconds = 1.50;
inline constexpr double ejectaCurtainLaunchDelayExponent = 1.5;
inline constexpr double craterFloorThermalCoolingBucketSeconds = 1.5;
inline constexpr double craterFloorVisibleIncandescenceThresholdKelvin = 580.0;
inline constexpr double craterFloorThermalInvalidationHysteresisKelvin = 40.0;

// Maxwell (1977) / Melosh (1989) gravity-regime crater excavation ramp: tau_exc = clamp(0.7 * sqrt(D_tc / g),
// 0.35, 1.40) s.
inline constexpr double craterExcavationMaxwellCoefficient = 0.70;
inline constexpr double craterExcavationMinimumDurationSeconds = 0.35;
inline constexpr double craterExcavationMaximumDurationSeconds = 1.40;
inline constexpr int craterExcavationQuantizedStepCount = 6;

// Transient in-flight capacities and persistent paged-history page sizes (no artificial history truncation caps).
inline constexpr std::size_t incomingBolideWakeVoxelCount = 28U;
inline constexpr std::size_t minimumBallisticEjectaSpawnCount = 480U;
inline constexpr std::size_t maximumSingleImpactBallisticEjectaSpawnCount = 1'536U;
inline constexpr double ballisticEjectaCountPerProjectileDiameterMeter = 180.0;
inline constexpr std::size_t maximumActiveBallisticEjectaVoxels = 2'048U;
inline constexpr std::size_t bolideCraterHistoryRecordsPerPage = 128U;
inline constexpr std::size_t bolideDepositedPatchHistoryRecordsPerPage = 64U;
inline constexpr std::size_t bolideProcessedEventHistoryRecordsPerPage = 512U;
inline constexpr float maximumDepositedColumnHeightMeters = 64.0f;

} // namespace derivean::engine::surfaceBolides
