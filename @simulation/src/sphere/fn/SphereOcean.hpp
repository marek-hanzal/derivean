#pragma once

#include "hydrology/constant/Water.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

class Workers;

// Radiative equilibrium sea surface temperature (K) before and after liquid limits.
double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin);
double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin,
                           double salinity = MatureSalinity);
Vec3 prevailingSphereWind(Vec3 direction, double angularSpeed);
double oceanIceCover(double salinity, double surfaceKelvin);

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST, salinity & sea ice
// (Stommel 1961; Millero 1978; Budyko 1969) directly on the planet's wet IcoGrid basins.
void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air = nullptr, Workers* workers = nullptr);

} // namespace derivean::sim
