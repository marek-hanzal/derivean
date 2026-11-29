#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

class Workers;

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST & salinity
// (Stommel 1961) directly on the planet's wet IcoGrid basins. Uses live SpectralAir winds when provided.
void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air = nullptr, Workers* workers = nullptr);

} // namespace derivean::sim
