#pragma once

#include "mantle/fn/MantleWater.hpp"

namespace derivean::sim {

struct SpherePlanet;

// Geologic water reservoirs in m³ of liquid equivalent.
double mantleWaterVolume(const SpherePlanet& planet);
double magmaticWaterVolume(const SpherePlanet& planet);
double rockWaterVolume(const SpherePlanet& planet);
double vaporWaterVolume(const SpherePlanet& planet);
// Relative geologic inventory error using the actual water in the spatial stocks.
double waterBudgetError(const SpherePlanet& planet);

mantle::MantleWaterInput planetMantleWaterInput(const SpherePlanet& planet);

} // namespace derivean::sim
