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

struct NetRadiativeBalanceResult {
    double updatedSpecificEnthalpyEquivalentKelvin = 0.0;
    double absorbedSolarEnthalpyEquivalentKelvin = 0.0;
    double radiatedEnthalpyEquivalentKelvin = 0.0;
};

// Broadband linear solar albedo derived from the material's linear reflectance (ITU-R BT.709 luminance).
double computeSurfaceSolarAlbedo(const MaterialProperties& materialProperties) noexcept;

// Piecewise-exact 3-regime analytical Stefan-Boltzmann + solar insolation integrator on conserved
// specific enthalpy theta = T + phi_m * (L_f / c_p) [K] across Liquid <-> Mush <-> Solid in both
// cooling (T > T_eq) and warming/melting (T < T_eq) directions, satisfying the exact conservation
// identity: updated + radiated - absorbed == initial to machine precision.
NetRadiativeBalanceResult advanceEnthalpyNetRadiativeBalance(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double absorbedSolarFluxWattsPerSquareMeter,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept;

// Phase-coupled net radiative balance (Budyko 1969 ice-albedo feedback, #83): analytically splits the step at
// the exact rheological lockup enthalpy threshold theta_lockup whenever a column freezes or melts across an
// optical albedo change (e.g., Water 0.242 <-> Ice 0.731), conserving updated + radiated - absorbed == initial.
NetRadiativeBalanceResult advanceEnthalpyPhaseCoupledRadiativeBalance(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double incidentSolarFluxWattsPerSquareMeter,
    double liquidSurfaceAlbedo,
    double solidSurfaceAlbedo,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept;

} // namespace derivean::simulation::material
