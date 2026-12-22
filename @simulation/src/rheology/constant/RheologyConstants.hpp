#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

namespace derivean::simulation::rheology {

// Smooth error-function transition half-width and reference crystal lock-up percolation threshold
// (simplified surrogate for Costa, Caricchi & Bagdassarov 2009).
// See docs/credits.md#radial-differentiation-and-isostasy-v6.
inline constexpr double defaultMeltPercolationThreshold = 0.40;
inline constexpr double defaultRheologicalTransitionWidth = 0.08;

// Exact SI molar gas constant R [J / (mol * K)] sourced from canonical material constants.
inline constexpr double molarGasConstantJoulesPerMoleKelvin = material::universalGasConstantJoulesPerMoleKelvin;

// Dimensionless Arrhenius thermal-activation ratios E_a / (R * T_reference) for liquid melt viscosity
// and fallback solid creep when a synthetic material omits explicit Karato & Wu (1993) activation energy.
// Solid Arrhenius exponent limits [-12, +28] permit cold rock to stiffen all the way to the physical
// binary64 guard (1e30 Pa*s) and hot young mantle to soften smoothly without artificial saturation.
inline constexpr double defaultLiquidArrheniusActivationRatio = 3.5;
inline constexpr double defaultSolidArrheniusActivationRatio = 18.0;
inline constexpr double minimumLiquidArrheniusExponent = -2.0;
inline constexpr double maximumLiquidArrheniusExponent = 6.0;
inline constexpr double minimumSolidArrheniusExponent = -12.0;
inline constexpr double maximumSolidArrheniusExponent = 28.0;

// Safety floor on temperature [K] inside Arrhenius reciprocal temperature ratios.
inline constexpr double minimumArrheniusTemperatureKelvin = 50.0;

// Upper viscosity bound [Pa*s] preserving finite binary64 arithmetic at cryogenic temperatures.
inline constexpr double maximumShearViscosityPascalSeconds = 1.0e30;

} // namespace derivean::simulation::rheology
