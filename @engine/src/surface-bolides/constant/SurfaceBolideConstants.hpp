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

// Far-approach 3D cluster visibility convergence: keeps the real 3D voxel cluster clearly visible from space
// while converging smoothly to exact physical dimensions within 10 km of the observer.
inline constexpr double localBolideFarVisibilityConvergenceDistanceMeters = 10'000.0;
inline constexpr double localBolideFarVisibilityFullDistanceMeters = 60'000.0;
inline constexpr double localBolideMinimumFarAngularDiameterRadians = 0.0048;

// Stefan-Boltzmann radiative cooling and Maxwell (1977) / Housen & Holsapple (2011) ejecta scaling constants.
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
inline constexpr double bolideSilicateRadiativeEmissivity = 0.90;
inline constexpr double bolideMetallicIronRadiativeEmissivity = 0.45;
inline constexpr double ejectaCouplingExponentMu = 0.55;
inline constexpr double ejectaMinimumLaunchSpeedMetersPerSecond = 8.0;
inline constexpr double ejectaMaximumLaunchSpeedMetersPerSecond = 160.0;
inline constexpr double craterFloorThermalCoolingBucketSeconds = 2.0;
inline constexpr double craterFloorVisibleIncandescenceThresholdKelvin = 580.0;

// Bounded capacities for persistent craters, deposited 0.25 m columns, and simultaneous ballistic ejecta voxels.
inline constexpr std::size_t maximumPersistentLiveBolideCraters = 256U;
inline constexpr std::size_t maximumActiveBallisticEjectaVoxels = 512U;
inline constexpr std::size_t maximumDepositedBolideVoxelColumns = 16'384U;
inline constexpr std::size_t maximumDepositedBolideVoxelPatches = 32U;
inline constexpr float maximumDepositedColumnHeightMeters = 8.0f;

} // namespace derivean::engine::surfaceBolides
