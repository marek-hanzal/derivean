#pragma once

namespace derivean::simulation::material {

// Stefan-Boltzmann outgoing net radiative heat flux [W/m^2] from a surface at temperatureKelvin
// into deep space at spaceTemperatureKelvin (Stefan 1879; Boltzmann 1884).
double computeRadiativeHeatFluxWattsPerSquareMeter(
    double thermalEmissivity,
    double temperatureKelvin,
    double spaceTemperatureKelvin
) noexcept;

// Exact closed-form analytical Stefan-Boltzmann radiative cooling integrator for a mixed thermal
// column of depth layerDepthMeters and volumetric heat capacity (rho * c_p) [J / (m^3 * K)].
// Integrates dT/dt = -k * (T^4 - T_space^4) unconditionally stably for arbitrary deltaSeconds > 0,
// is semigroup-exact across multi-year time jumps for T >> T_space, and respects T_new >= T_space.
double advanceTemperatureRadiativeCooling(
    double initialTemperatureKelvin,
    double thermalEmissivity,
    double volumetricHeatCapacityJoulesPerCubicMeterKelvin,
    double layerDepthMeters,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept;

} // namespace derivean::simulation::material
