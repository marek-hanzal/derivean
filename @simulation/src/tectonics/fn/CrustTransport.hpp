#pragma once

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void moveCrust(planet::Planet& planet, std::span<const double> flux, double dtYears, core::Workers* workers,
               bool writeDivergence = true);

} // namespace derivean::tectonics
