#pragma once

#include "mantle/fn/MantleWater.hpp"

namespace derivean::planet {

struct Planet;

// Geologic water reservoirs in m^3 of liquid equivalent.
double mantleWaterVolume(const Planet& planet);
double magmaticWaterVolume(const Planet& planet);
double rockWaterVolume(const Planet& planet);
double vaporWaterVolume(const Planet& planet);
// Relative geologic inventory error using the actual water in the spatial stocks.
double waterBudgetError(const Planet& planet);

mantle::MantleWaterInput planetMantleWaterInput(const Planet& planet);

} // namespace derivean::planet
