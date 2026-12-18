#pragma once

#include <cstdint>

namespace derivean::simulation::radialMechanics {

// IAU 2015 nominal solar gravitational parameter (GM_sun) in m^3 / s^2.
// See docs/credits.md#radial-differentiation-and-isostasy-v6.
inline constexpr double solarGravitationalParameterCubicMetersPerSecondSquared = 1.3271244e20;

// Degree-2 tidal radial Love numbers for Earth-like terrestrial planets (Love 1909; Murray & Dermott 1999 §4.4):
// hydrostatic fluid magma ocean h_2^fluid = 1 + k_2^fluid ~ 1.93, solid elastic mantle/crust h_2^solid ~ 0.61.
inline constexpr double fluidDegreeTwoTidalLoveNumber = 1.93;
inline constexpr double solidElasticDegreeTwoTidalLoveNumber = 0.61;
inline constexpr double solidElasticTidalYieldFactor =
    solidElasticDegreeTwoTidalLoveNumber / fluidDegreeTwoTidalLoveNumber;

// Unconditional per-interface species exchange fraction cap per substep (< 0.5 guarantees strict
// positivity of mass and internal energy across simultaneous inner and outer radial faces).
inline constexpr double defaultMaximumSettlingFractionPerSubstep = 0.45;

inline constexpr std::uint32_t defaultMaximumSettlingSubsteps = 36U;
inline constexpr std::uint32_t defaultMaximumHydrostaticIterations = 24U;
inline constexpr double defaultHydrostaticRelativeRadiusTolerance = 1.0e-10;
inline constexpr double defaultSpeciesMassConservationRelativeTolerance = 1.0e-13;
inline constexpr double defaultRadialEnergyBalanceRelativeTolerance = 1.0e-10;

} // namespace derivean::simulation::radialMechanics
