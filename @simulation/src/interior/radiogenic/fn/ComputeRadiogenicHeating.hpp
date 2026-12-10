#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"

namespace derivean::simulation::interior {

// Returns instantaneous Bulk Silicate Earth 4-isotope radiogenic specific heat production [W / kg]
// at planetary age `planetaryAgeSeconds` (0 = Year-0 post-Theia, 4.568 Gyr = present day).
double computeInstantaneousRadiogenicPowerWattsPerKilogram(const PlanetInteriorConfiguration& configuration,
                                                           double planetaryAgeSeconds) noexcept;

// Returns exact closed-form semigroup-invariant integral of 4-isotope radiogenic specific energy [J / kg]
// over [startPlanetaryAgeSeconds, startPlanetaryAgeSeconds + deltaSeconds] (Turcotte & Schubert 2014).
double computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(const PlanetInteriorConfiguration& configuration,
                                                                double startPlanetaryAgeSeconds,
                                                                double deltaSeconds) noexcept;

// Returns exact mantle temperature increment [K] from 4-isotope radiogenic decay over [t0, t0 + dt]
// for GPU uniform packing.
double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(const PlanetInteriorConfiguration& configuration,
                                                             double startPlanetaryAgeSeconds,
                                                             double deltaSeconds) noexcept;

} // namespace derivean::simulation::interior
