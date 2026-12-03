#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/constant/Salinity.hpp"
#include "planet/type/Planet.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::ocean {

inline constexpr double OceanMixedLayerDepthM = 60.0; // m, surface mixed-layer depth for air-sea / upwelling exchange

// Abyssal deep-ocean temperature (K) coupled to surface temperature and salinity-dependent freezing/density.
double abyssalOceanKelvin(double surfaceKelvin, double boilingKelvin, double salinity = MatureSalinity);

// Radiative equilibrium sea surface temperature (K) before and after liquid limits.
double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin);
double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin,
                           double salinity = MatureSalinity);
geometry::Vec3 prevailingWind(geometry::Vec3 direction, double angularSpeed);
double oceanIceCover(double salinity, double surfaceKelvin);

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST, salinity & sea ice
// (Stommel 1961; Millero 1978; Budyko 1969) directly on the planet's wet IcoGrid basins.
// Pass per-cell surface marine winds in `surfaceWind`, or an empty span to fall back to `prevailingWind`.
void solveOcean(planet::Planet& planet, std::span<const geometry::Vec3> surfaceWind = {},
                core::Workers* workers = nullptr);

} // namespace derivean::ocean
