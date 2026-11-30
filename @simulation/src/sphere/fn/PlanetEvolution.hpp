#pragma once

#include "sphere/fn/SphereLid.hpp"

namespace derivean::sim {

class Workers;

// Seeds initial t = 0 physical and chemical planetary state from `planet.seed` (RNG sets only
// initial thermal/chemical reservoirs; all subsequent evolution is integrated physically).
void seedInitialPlanetaryState(SpherePlanet& planet);

// Integrates mantle and atmosphere heat and the water phase for `dtYears`.
LidHeat stepPlanetaryState(SpherePlanet& planet, double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
