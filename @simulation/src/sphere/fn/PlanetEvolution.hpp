#pragma once

#include "tectonics/fn/LidCooling.hpp"

namespace derivean::core { class Workers; }

namespace derivean::sim {

// Seeds initial t = 0 physical and chemical planetary state from `planet.seed` (RNG sets only
// initial thermal/chemical reservoirs; all subsequent evolution is integrated physically).
void seedInitialPlanetaryState(planet::Planet& planet);

// Integrates mantle and atmosphere heat and the water phase for `dtYears`.
tectonics::LidHeat stepPlanetaryState(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr);

} // namespace derivean::sim
