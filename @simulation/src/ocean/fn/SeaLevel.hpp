#pragma once

#include "planet/type/Planet.hpp"

namespace derivean::ocean {

// Conserves the shared liquid inventory across the ocean, marine pools and standing lakes.
// The intermediate geological stages need water heads without the live astronomical tide moments.
void solveSeaLevel(planet::Planet& planet, bool calculateTides = true);

} // namespace derivean::ocean
