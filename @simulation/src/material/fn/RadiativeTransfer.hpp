#pragma once

#include "material/type/MaterialProperties.hpp"

namespace derivean::simulation::material {

// Stefan-Boltzmann outgoing net radiative heat flux [W/m^2] from a surface at temperatureKelvin
// into deep space at spaceTemperatureKelvin (Stefan 1879; Boltzmann 1884).
double computeRadiativeHeatFluxWattsPerSquareMeter(
    double thermalEmissivity,
    double temperatureKelvin,
    double spaceTemperatureKelvin
) noexcept;

// Exact closed-form analytical Stefan-Boltzmann radiative cooling integrator for a single-phase column
// of depth layerDepthMeters and volumetric heat capacity (rho * c_p) [J / (m^3 * K)].
double advanceTemperatureRadiativeCooling(
    double initialTemperatureKelvin,
    double thermalEmissivity,
    double volumetricHeatCapacityJoulesPerCubicMeterKelvin,
    double layerDepthMeters,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept;

// Piecewise-exact 3-regime analytical Stefan-Boltzmann radiative cooling integrator on conserved
// specific enthalpy theta = T + phi_m * (L_f / c_p) [K] across Liquid -> Mush (latent heat release) -> Solid
// (Stefan 1879; Boltzmann 1884; Lebrun et al. 2013). Semigroup-exact across arbitrary step durations.
double advanceEnthalpyRadiativeCooling(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept;

} // namespace derivean::simulation::material
