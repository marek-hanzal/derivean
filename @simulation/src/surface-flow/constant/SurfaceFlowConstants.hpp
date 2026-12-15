#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow {

// Regularization floor [m] inside drag denominators 3 * nu / max(h, h_min)^2.
inline constexpr double defaultMinimumMobileDepthMeters = 1.0e-3;

// Wetting/drying depth threshold [m] below which a mobile film is treated as dry.
inline constexpr double defaultWettingThresholdMeters = 1.0e-6;

// Dimensionless quadratic bottom drag coefficient for low-viscosity turbulent gravity waves.
inline constexpr double defaultTurbulentDragCoefficient = 2.5e-3;

// Crystal-lock liquid mass fraction threshold below which mobile flow solidifies onto bedElevationMeters,
// and remelting unlock threshold above which accreted bed thickness remobilizes into mobileDepthMeters.
inline constexpr double defaultSolidificationLockLiquidFraction = 0.15;
inline constexpr double defaultRemeltingUnlockLiquidFraction = 0.35;

// Characteristic phase-lock transfer rate [s^-1] once liquidMassFraction drops below solidificationLockLiquidFraction.
inline constexpr double defaultSolidificationRatePerSecond = 0.35;

// Conductive surface thermal boundary-layer skin thickness [m] coupling thin mobile films and exposed
// solidified beds to the upper rock skin (delta = 2 * sqrt(kappa * t) for silicate rock over ~155 s;
// Turcotte & Schubert 2014, Chapter 4). Prevents unphysical single-step thermal collapse as h -> 0.
inline constexpr double defaultSurfaceThermalSkinMeters = 0.025;

// Backwards-compatible alias for exposed solid bed thermal skin thickness [m].
inline constexpr double defaultSolidBedThermalSkinMeters = defaultSurfaceThermalSkinMeters;

// Cosmic microwave background radiative sink temperature [K] (Fixsen 2009).
inline constexpr double defaultSpaceSinkTemperatureKelvin = 2.72548;

inline constexpr double defaultConjugateGradientRelativeTolerance = 1.0e-12;
inline constexpr std::uint32_t defaultMaximumConjugateGradientIterations = 1024U;
inline constexpr double defaultVolumeConservationRelativeTolerance = 1.0e-12;
inline constexpr double defaultSpeciesMassConservationRelativeTolerance = 1.0e-13;
inline constexpr double defaultPlanetEnergyBalanceRelativeTolerance = 1.0e-10;

// Maximum fraction of a planetary Voronoi surface cell volume allowed to transfer laterally in one step,
// ensuring strictly positive remaining column mass and volume for EOS recovery.
inline constexpr double defaultMaximumPlanetarySurfaceTransferFraction = 0.85;

// Fixed deterministic chunk size for parallel WorkQueue reductions (guarantees bitwise 1T == NT equality).
inline constexpr std::size_t parallelCellChunkSize = 256U;
inline constexpr std::size_t parallelEdgeChunkSize = 512U;

} // namespace derivean::simulation::surfaceFlow
