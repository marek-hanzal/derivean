#pragma once

#include <cstdint>

namespace derivean::simulation::radialMechanics {

// IAU 2015 nominal solar gravitational parameter (GM_sun) in m^3 / s^2.
// See docs/credits.md#radial-differentiation-and-isostasy-v6.
inline constexpr double solarGravitationalParameterCubicMetersPerSecondSquared = 1.3271244e20;

// Smooth error-function transition half-width in melt fraction across the rheological
// disaggregation threshold (Costa, Caricchi & Bagdassarov 2009).
inline constexpr double defaultRheologicalTransitionWidth = 0.08;

// Ratio of solid-elastic to hydrostatic-fluid degree-2 tidal radial Love number (h_2^solid / h_2^fluid ~ 0.61 / 1.93;
// Love 1909; Murray & Dermott 1999). Fluid shells approach 1.0; solid shells damp to this elastic factor.
inline constexpr double solidElasticTidalYieldFactor = 0.316;

// Unconditional per-interface species exchange fraction cap per substep (< 0.5 guarantees strict
// positivity of mass and internal energy across simultaneous inner and outer radial faces).
inline constexpr double defaultMaximumSettlingFractionPerSubstep = 0.45;

inline constexpr std::uint32_t defaultMaximumSettlingSubsteps = 16U;
inline constexpr std::uint32_t defaultMaximumHydrostaticIterations = 24U;
inline constexpr double defaultHydrostaticRelativeRadiusTolerance = 1.0e-10;
inline constexpr double defaultSpeciesMassConservationRelativeTolerance = 1.0e-13;
inline constexpr double defaultRadialEnergyBalanceRelativeTolerance = 1.0e-10;

} // namespace derivean::simulation::radialMechanics
