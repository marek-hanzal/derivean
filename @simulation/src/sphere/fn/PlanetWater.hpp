#pragma once

#include "mantle/fn/MantleWater.hpp"

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::sim {
// Geologic water reservoirs in m³ of liquid equivalent.
double mantleWaterVolume(const planet::Planet& planet);
double magmaticWaterVolume(const planet::Planet& planet);
double rockWaterVolume(const planet::Planet& planet);
double vaporWaterVolume(const planet::Planet& planet);
// Relative geologic inventory error using the actual water in the spatial stocks.
double waterBudgetError(const planet::Planet& planet);

mantle::MantleWaterInput planetMantleWaterInput(const planet::Planet& planet);

} // namespace derivean::sim
