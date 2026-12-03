#pragma once

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
// Move mantle melt into hot crust and publish the energy exchanged by both
// the mantle and the surface over the interval.
void stepSphereHeatPipes(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr);

// Total dissolved CO₂ currently stored across all crustal magmatic stocks (mol).
double magmaticCrustCarbonMol(const planet::Planet& planet);

} // namespace derivean::sim
