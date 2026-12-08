#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"

namespace derivean::simulation::interior {

// Returns temperature-modulated convective thermal boundary layer thickness [m] (Sleep 1990).
double computeEffectiveBoundaryLayerThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin
) noexcept;

// Returns magmatic heat-pipe advective conductance [W / (m^2 * K)] above hot buoyant plumes (Moore & Webb 2013).
double computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double crustThicknessMeters
) noexcept;

// Returns the physical Rayleigh number prefactor (rho_m * g * alpha * H_u^3) / (kappa_m * eta_ref) [1 / K]
// for GPU uniform packing (Rayleigh 1916; Chandrasekhar 1961; Turcotte & Schubert 2014).
double computeMantleRayleighPrefactorPerKelvin(
    const PlanetInteriorConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Returns convective equilibrium lithosphere thickness [m] (Korenaga 2008; Turcotte & Schubert 2014).
double computeConvectiveEquilibriumCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin
) noexcept;

// Resolves initial crust thickness [m] at t = 0: explicit value when >= 0, otherwise 0 m for molten silicate
// magma oceans and convective equilibrium lithosphere for pre-solidified or non-silicate surfaces.
double resolveInitialCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    bool isMoltenSilicateRegime
) noexcept;

// Computes instantaneous conductive/convective geothermal heat flux q_geo = G * (T_m - T_s) [W / m^2].
double computeInstantaneousGeothermalFluxWattsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double crustThicknessMeters
) noexcept;

} // namespace derivean::simulation::interior
