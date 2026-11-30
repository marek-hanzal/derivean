#pragma once

namespace derivean::sim {

struct SpherePlanet;
class Workers;

// Move mantle melt into hot crust and publish the energy exchanged by both
// the mantle and the surface over the interval.
void stepSphereHeatPipes(SpherePlanet& planet, double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
