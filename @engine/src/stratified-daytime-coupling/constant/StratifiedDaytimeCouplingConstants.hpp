#pragma once

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Default strict relative mass-conservation tolerance across the coupled stratified-volume and
// surface-flow system (rejects any substage or full step exceeding this threshold).
inline constexpr double defaultCoupledConservationRelativeTolerance = 1.0e-11;
inline constexpr double defaultCoupledConservationAbsoluteFloorKilograms = 1.0e-12;

// Porous-surface bidirectional exchange thresholds and numerical bounds.
inline constexpr double defaultSpringSeepageMinimumSaturationFraction = 0.78;
inline constexpr double defaultBankImbibitionMinimumFlowDepthMeters = 1.0e-4;
inline constexpr double defaultAmbientAirTemperatureKelvin = 288.15;
inline constexpr double defaultSpringMouthExposureExchangeScale = 1.0;
inline constexpr double minimumCoupledTransferMassKilograms = 1.0e-15;
inline constexpr double minimumCoupledCellSpacingMeters = 1.0e-3;
inline constexpr double minimumCoupledBedElevationChangeMeters = 1.0e-9;

// Iverson (2000, DOI 10.1029/2000WR900090, Eqs. 1-3 & 27) Mohr-Coulomb infinite-slope stability
// and continuum-closure granular friction constants.
inline constexpr double minimumSlopeDipTangent = 1.0e-3;
inline constexpr double minimumSlopeDrivingShearStressPascals = 1.0e-3;
inline constexpr double defaultBeddingCohesionCouplingFactor = 1.0;
inline constexpr double baseGranularInternalFrictionTangent = 0.58;
inline constexpr double interlockFrictionRatioScale = 0.14;
inline constexpr double damageFrictionReductionScale = 0.14;
inline constexpr double minimumInternalFrictionTangent = 0.25;
inline constexpr double maximumInternalFrictionTangent = 1.20;
inline constexpr double kineticRunoutFrictionRatio = 0.65;
inline constexpr std::uint32_t defaultMaximumLandslideRunoutSteps = 64U;
inline constexpr double minimumLandslideRunoutDropMeters = 1.0e-4;

// Coseismic loading amplification and fracture damage accumulation constants (Snow 1969 cubic permeability coupling).
inline constexpr double coseismicHorizontalFlexuralAmplificationFactor = 1.5;
inline constexpr double defaultCoseismicDamageInitiationAccelerationMetersPerSecondSquared = 1.2;
inline constexpr double defaultCoseismicDamageAccumulationScale = 0.12;
inline constexpr double minimumCoseismicAttenuationRadiusMeters = 1.0;
inline constexpr double coseismicBallisticImpulseDurationSeconds = 0.5;

// Aerodynamic deflation constants: Bagnold (1941) / Shao & Lu (2000) fluid threshold + Fecan, Marticorena &
// Bergametti (1999, DOI 10.1007/s00585-999-0149-7, Eqs. 14-15) capillary moisture cohesion stiffening.
inline constexpr double defaultSurfaceAirDensityKilogramsPerCubicMeter = 1.225;
inline constexpr double defaultAerodynamicDragCoefficient = 2.5e-3;
inline constexpr double defaultClayMassFractionPercent = 3.0;
inline constexpr double fecanClayLinearCoefficient = 0.17;
inline constexpr double fecanClayQuadraticCoefficient = 0.0014;
inline constexpr double fecanMoistureCohesionCoefficient = 1.21;
inline constexpr double fecanMoistureCohesionExponent = 0.68;
inline constexpr double defaultCementationShearCouplingFactor = 1.0;
inline constexpr double defaultAerodynamicSaltationEfficiency = 1.0;
inline constexpr double defaultAerodynamicSubmergedDepthCutoffMeters = 1.0e-3;
inline constexpr double aerodynamicExcessStressFluxCoefficient = 5.0;

// Impactor multi-span excavation and Melosh (1989) ejecta blanket scaling constants.
inline constexpr double defaultImpactorEjectaRimOuterRadiusMultiplier = 2.2;
inline constexpr double defaultImpactorSubCraterFractureRadiusMultiplier = 1.6;
inline constexpr double defaultImpactorEjectaBlanketPowerExponent = 3.0;
inline constexpr double defaultImpactorPeakShockDamageFraction = 0.65;

// Selective dirty-region invalidation grid dimensions (matching volumetric 4 m bricks and Jolt collision tiles).
inline constexpr std::uint32_t defaultDirtyVolumetricBrickEdgeMeters = 4U;
inline constexpr std::uint32_t defaultDirtyCollisionTileEdgeMeters = 4U;
inline constexpr double dirtySpanComparisonTolerance = 1.0e-9;
inline constexpr std::uint32_t invalidCoupledSurfaceFlowCellIndex = 0xFFFF'FFFFU;

// Fixed canonical DayTime physical quantum (exact IEEE-754 binary fraction 1/4 s) and bounded session
// hazard/forcing log capacity for route-independent deterministic catch-up.
inline constexpr double canonicalDaytimeQuantumSeconds = 0.25;
inline constexpr std::size_t maximumRecordedDaytimeSessionQuanta = 4'096U;

} // namespace derivean::engine::stratifiedDaytimeCoupling
