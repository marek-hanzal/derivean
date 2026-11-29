#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

class Workers;

// Radiative equilibrium sea surface temperature (K) as a function of cos(lat), planet cooling state, and magma fraction.
double equilibriumOceanSst(double cosLat, double surfaceKelvin, double magma = 0.0);

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST, salinity & sea ice
// (Stommel 1961; Millero 1978; Budyko 1969) directly on the planet's wet IcoGrid basins.
void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air = nullptr, Workers* workers = nullptr);

} // namespace derivean::sim
