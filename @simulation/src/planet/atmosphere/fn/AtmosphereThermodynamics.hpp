#pragma once

#include "planet/atmosphere/type/DryConvectiveNeutralState.hpp"
#include "planet/type/PlanetAtmosphereConfiguration.hpp"

namespace derivean::simulation::planet {

double computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(
    const PlanetAtmosphereConfiguration& configuration
) noexcept;

double computeAtmospherePoissonExponent(
    const PlanetAtmosphereConfiguration& configuration
) noexcept;

double computeAtmosphereReferenceColumnMassKilogramsPerSquareMeter(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Flux longwave mass absorption coefficient [m^2/kg] including longwaveDiffusivityFactor,
// so per-layer flux optical depth is kappa_longwave * layerMassKilogramsPerSquareMeter.
double computeAtmosphereLongwaveMassAbsorptionCoefficient(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Broadband shortwave mass absorption coefficient [m^2/kg],
// so per-layer shortwave optical depth is kappa_shortwave * layerMassKilogramsPerSquareMeter.
double computeAtmosphereShortwaveMassAbsorptionCoefficient(
    const PlanetAtmosphereConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Hydrostatic Exner pressure ratio (p_upper / p_lower)^kappa = (m_upper / (m_lower + 2 * m_upper))^kappa
// between the midpoints of the upper and lower atmospheric layers (Vallis 2017 Ch. 3; Pierrehumbert 2010 Ch. 2).
double computeAtmosphereExnerPressureRatio(
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double poissonExponent
) noexcept;

// Ideal-gas near-surface air density rho_air = (m_total * g) / (R_d * max(T_lower, T_floor)) [kg/m^3].
double computeAtmosphereNearSurfaceAirDensityKilogramsPerCubicMeter(
    double totalColumnMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    double specificGasConstantJoulesPerKilogramKelvin,
    double lowerLayerTemperatureKelvin,
    double minimumAtmosphereTemperatureKelvin
) noexcept;

// Bulk aerodynamic sensible heat conductance k_H = rho_air * c_p * C_H * sqrt(|u_1|^2 + U_min^2) [W/(m^2*K)]
// (Garratt 1992 Ch. 4-5 & 9). Vanishes identically when lowerLayerMass <= 0 or C_H <= 0.
double computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    double lowerLayerTemperatureKelvin,
    double lowerLayerWindSpeedMetersPerSecond
) noexcept;

// Analytic one-sided dry adiabatic neutral equilibrium target between lower and upper layers
// (Pierrehumbert 2010 Ch. 4). Conserves m_1 * c_p * T_1 + m_2 * c_p * T_2 identically.
DryConvectiveNeutralState computeDryConvectiveNeutralState(
    double lowerLayerMassKilogramsPerSquareMeter,
    double upperLayerMassKilogramsPerSquareMeter,
    double lowerLayerTemperatureKelvin,
    double upperLayerTemperatureKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double poissonExponent
) noexcept;

} // namespace derivean::simulation::planet
