#pragma once

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

void remeltOpenCrust(planet::Planet& planet);
void exchangeCrust(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr);
void updateCrustGeotherm(planet::Planet& planet, core::Workers* workers = nullptr);

} // namespace derivean::tectonics
