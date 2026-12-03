#pragma once

#include "sphere/fn/SphereLid.hpp"

namespace derivean::core { class Workers; }

namespace derivean::sim {

// Seeds initial t = 0 physical and chemical planetary state from `planet.seed` (RNG sets only
// initial thermal/chemical reservoirs; all subsequent evolution is integrated physically).
void seedInitialPlanetaryState(SpherePlanet& planet);

// Integrates mantle and atmosphere heat and the water phase for `dtYears`.
LidHeat stepPlanetaryState(SpherePlanet& planet, double dtYears, core::Workers* workers = nullptr);

} // namespace derivean::sim
