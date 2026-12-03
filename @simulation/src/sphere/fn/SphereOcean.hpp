#pragma once

#include "ocean/constant/Salinity.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

namespace derivean::core { class Workers; }

namespace derivean::sim {

inline constexpr double OceanMixedLayerDepthM = 60.0; // m, surface mixed-layer depth for air-sea / upwelling exchange

// Abyssal deep-ocean temperature (K) coupled to surface temperature and salinity-dependent freezing/density.
double abyssalOceanKelvin(double surfaceKelvin, double boilingKelvin, double salinity = ocean::MatureSalinity);

// Radiative equilibrium sea surface temperature (K) before and after liquid limits.
double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin);
double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin,
                           double salinity = ocean::MatureSalinity);
geometry::Vec3 prevailingSphereWind(geometry::Vec3 direction, double angularSpeed);
double oceanIceCover(double salinity, double surfaceKelvin);

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST, salinity & sea ice
// (Stommel 1961; Millero 1978; Budyko 1969) directly on the planet's wet IcoGrid basins.
void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air = nullptr, core::Workers* workers = nullptr);

} // namespace derivean::sim
