#pragma once

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Cosmic microwave background equilibrium temperature (Fixsen 2009, ApJ 707, 916-920: 2.72548 +/- 0.00057 K).
// See docs/credits.md#planetary-thermal-evolution-v6.
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

inline constexpr std::uint32_t defaultMaximumAdaptiveSubsteps = 32U;
inline constexpr double defaultMaximumRelativeTemperatureChangePerSubstep = 0.15;
inline constexpr double defaultNewtonRelativeTolerance = 1.0e-11;
inline constexpr std::uint32_t defaultMaximumNewtonIterations = 64U;
inline constexpr double defaultConjugateGradientRelativeTolerance = 1.0e-13;
inline constexpr std::uint32_t defaultMaximumConjugateGradientIterations = 1024U;
inline constexpr double defaultEnergyBalanceRelativeTolerance = 1.0e-10;

// Effective conductive thermal boundary-layer skin thicknesses [m] for the radiative-conductive
// surface flux balance G_lid(T_cell, phi_liq) * (T_cell - T_skin) + P_solar = eps * sigma * (T_skin^4 - T_space^4):
// - Molten magma-ocean foundering chill skin (Solomatov 2000; Elkins-Tanton 2008): ~0.25 m gives ~20 kW/m^2 at 2000 K.
// - Solid conductive crust skin cap (Turcotte & Schubert 2014 Ch. 4, diffusive chill-crust scale 2*sqrt(kappa*t)):
//   bounded by each cell's geometric half-thickness (r_outer - r_centroid) so fine meshes use exact half-cell
//   conduction while coarse 100 km outer shells stay coupled to radiative surface equilibrium at Gyr ages.
inline constexpr double defaultMoltenConvectiveSkinMeters = 0.25;
inline constexpr double defaultMaximumSolidConductiveSkinMeters = 30.0;

} // namespace derivean::simulation::thermalEvolution
