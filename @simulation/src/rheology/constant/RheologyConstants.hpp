#pragma once

namespace derivean::simulation::rheology {

// Smooth error-function transition half-width in melt fraction across the rheological
// crystal lock-up threshold (Costa, Caricchi & Bagdassarov 2009).
// See docs/credits.md#radial-differentiation-and-isostasy-v6.
inline constexpr double defaultRheologicalTransitionWidth = 0.08;

// Dimensionless Arrhenius thermal-activation ratios E_a / (R * T_reference) controlling smooth
// temperature sensitivity of liquid melt viscosity above liquidus and solid creep viscosity below solidus.
// Bounded exponents prevent floating-point overflow across the full [0, 20,000 K] EOS range.
inline constexpr double defaultLiquidArrheniusActivationRatio = 3.5;
inline constexpr double defaultSolidArrheniusActivationRatio = 6.0;
inline constexpr double minimumLiquidArrheniusExponent = -2.0;
inline constexpr double maximumLiquidArrheniusExponent = 6.0;
inline constexpr double minimumSolidArrheniusExponent = -4.0;
inline constexpr double maximumSolidArrheniusExponent = 6.0;

// Safety floor on temperature [K] inside Arrhenius reciprocal temperature ratios.
inline constexpr double minimumArrheniusTemperatureKelvin = 50.0;

// Upper viscosity bound [Pa*s] preserving finite binary64 arithmetic at cryogenic temperatures.
inline constexpr double maximumShearViscosityPascalSeconds = 1.0e30;

} // namespace derivean::simulation::rheology
