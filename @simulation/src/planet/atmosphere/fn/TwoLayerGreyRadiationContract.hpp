#pragma once

#include "planet/atmosphere/type/TwoLayerOpticalProperties.hpp"
#include "planet/atmosphere/type/TwoLayerRadiativeEquilibrium.hpp"
#include "planet/atmosphere/type/TwoLayerRadiativeFluxes.hpp"
#include "planet/type/PlanetAtmosphereConfiguration.hpp"

namespace derivean::simulation::planet {

// Evaluates mass-proportional two-stream optical depths, transmittances, and emissivities/absorptivities
// (Pierrehumbert 2010 Ch. 3-4). Vanishes identically in the vacuum limit (mass == 0).
TwoLayerOpticalProperties evaluateTwoLayerOpticalProperties(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Evaluates instantaneous two-stream grey broadband shortwave and longwave fluxes with Kirchhoff surface
// reflection and cancellation-free background anomaly formulation relative to sigma * T_space^4
// (Pierrehumbert 2010 Ch. 3-4; Sterbenz 1974; Higham 2002).
TwoLayerRadiativeFluxes evaluateTwoLayerGreyRadiativeFluxes(
    const TwoLayerOpticalProperties& opticalProperties,
    double surfaceThermalEmissivity,
    double surfaceSolarAlbedo,
    double incidentSolarFluxWattsPerSquareMeter,
    double surfaceTemperatureKelvin,
    double lowerLayerTemperatureKelvin,
    double upperLayerTemperatureKelvin,
    double spaceBackgroundTemperatureKelvin
) noexcept;

// Evaluates the closed-form analytic two-layer grey radiative equilibrium temperatures (T_surface, T_lower, T_upper)
// for pure radiative balance (sensibleHeatTransferCoefficient == 0, Pierrehumbert 2010 Ch. 3-4).
TwoLayerRadiativeEquilibrium computeAnalyticTwoLayerRadiativeEquilibrium(
    const TwoLayerOpticalProperties& opticalProperties,
    double surfaceThermalEmissivity,
    double surfaceSolarAlbedo,
    double incidentSolarFluxWattsPerSquareMeter,
    double spaceBackgroundTemperatureKelvin
) noexcept;

} // namespace derivean::simulation::planet
