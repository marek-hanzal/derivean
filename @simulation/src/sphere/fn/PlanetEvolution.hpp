#pragma once

#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

// Critical conductive oceanic lithosphere thickness (m) required for negative buoyancy and
// hydrated subduction initiation under declining radiogenic mantle heat flux (Korenaga 2013).
inline constexpr double CriticalSubductionLithosphereM = 27'000.0;

// Seeds initial t = 0 physical and chemical planetary state from `planet.seed` (RNG sets only
// initial thermal/chemical reservoirs; all subsequent evolution is integrated physically).
void seedInitialPlanetaryState(SpherePlanet& planet);

// Integrates coupled radiative cooling, Clausius-Clapeyron ocean condensation, Walker-Hays-Kasting
// carbonate-silicate weathering, conductive lithosphere growth, redox titration (GOE), and biosphere
// emergence forward by `dtYears` using bit-exact math.
void stepPlanetaryState(SpherePlanet& planet, double dtYears);

} // namespace derivean::sim
