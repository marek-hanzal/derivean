#pragma once

#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

class Workers;

// Evolves the planet from a molten Hadean magma ocean (t = 0) to `time` years using purely physical
// mantle convection, tidal rotation braking, viscoplastic yield-stress plates and closed budgets.
SpherePlanet evolveSpherePlanet(uint64_t seed, double time, int icoLevel = 6, Workers* workers = nullptr);

// Advances the same physical laws continuously by `dtYears` (callable during live gameplay!).
// Returns true if surface elevation / sea level were updated.
bool stepSpherePlanet(SpherePlanet& planet, double dtYears);

// Solves exact global sea level conserving `planet.surfaceWater` over exact spherical Voronoi areas.
void solveSphereSeaLevel(SpherePlanet& planet, double freshwaterVolume = 0.0);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double budgetError(const SpherePlanet& planet);

} // namespace derivean::sim
