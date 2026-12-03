#pragma once

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;
// Move mantle melt into hot crust and publish the energy exchanged by both
// the mantle and the surface over the interval.
void stepSphereHeatPipes(SpherePlanet& planet, double dtYears, core::Workers* workers = nullptr);

// Total dissolved CO₂ currently stored across all crustal magmatic stocks (mol).
double magmaticCrustCarbonMol(const SpherePlanet& planet);

} // namespace derivean::sim
