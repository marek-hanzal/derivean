#pragma once

#include "tectonics/fn/LidCooling.hpp"

namespace derivean::core { class Workers; }

namespace derivean::planet {

struct Planet;

// Seeds initial t = 0 physical and chemical planetary state from `planet.seed` (RNG sets only
// initial thermal/chemical reservoirs; all subsequent evolution is integrated physically).
void seedInitialPlanetaryState(Planet& planet);

// Integrates mantle and atmosphere heat and the water phase for `dtYears`.
tectonics::LidHeat stepPlanetaryState(Planet& planet, double dtYears, core::Workers* workers = nullptr);

// Conservatively advances spatial SIA ice sheets and viscoelastic GIA load over `dtMyr`.
double updateContinentalIceSheets(Planet& planet, double dtMyr, bool localSurface, core::Workers* workers = nullptr);

} // namespace derivean::planet
