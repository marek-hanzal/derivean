#pragma once

#include "interior/type/InteriorThermalStepResult.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/type/MaterialProperties.hpp"

namespace derivean::simulation::interior {

// Returns mantle areal heat capacity C_mantle = rho_m * c_p,m * H_m [J / (m^2 * K)].
double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns instantaneous Bulk Silicate Earth 4-isotope radiogenic specific heat production [W / kg]
// at planetary age `planetaryAgeSeconds` (0 = Year-0 post-Theia, 4.568 Gyr = present day).
double computeInstantaneousRadiogenicPowerWattsPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double planetaryAgeSeconds
) noexcept;

// Returns exact closed-form semigroup-invariant integral of 4-isotope radiogenic specific energy [J / kg]
// over [startPlanetaryAgeSeconds, startPlanetaryAgeSeconds + deltaSeconds] (Turcotte & Schubert 2014).
double computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept;

// Returns exact mantle temperature increment [K] from 4-isotope radiogenic decay over [t0, t0 + dt].
double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept;

// Returns temperature-modulated convective thermal boundary layer thickness [m]:
// hot buoyant plumes thin the boundary layer while cold downwellings thicken it (Sleep 1990).
double computeEffectiveBoundaryLayerThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin
) noexcept;

// Returns magmatic heat-pipe advective conductance [W / (m^2 * K)] above hot buoyant plumes
// exceeding `plumeHeatPipeThresholdTemperatureKelvin`, attenuated as rigid lithosphere thickens
// past the dike-penetration scale (Moore & Webb 2013).
double computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double crustThicknessMeters
) noexcept;

// Returns antisymmetric orthogonal Voronoi-Delaunay lateral mantle heat flux [K * m^2 / s]
// from cell 1 to cell 2 combining thermal diffusion and deep-mantle buoyant convective return flow
// with proportional explicit stability clamping (Schubert et al. 2001; Sleep 1990).
double computeLateralMantleEdgeHeatFlux(
    const PlanetInteriorConfiguration& configuration,
    double firstMantleTemperatureDeltaKelvin,
    double secondMantleTemperatureDeltaKelvin,
    double firstConvectivePotentialKelvin,
    double secondConvectivePotentialKelvin,
    double edgeLengthMeters,
    double centerDistanceMeters,
    double minimumIncidentCellAreaSquareMeters,
    double deltaSeconds
) noexcept;

// Returns convective equilibrium lithosphere thickness [m] where conductive lid flux balances
// parameterized mantle convective heat flux q_conv(T_m, T_s) (Korenaga 2008; Turcotte & Schubert 2014).
double computeConvectiveEquilibriumCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin
) noexcept;

// Resolves initial crust thickness [m]: explicit value when >= 0, otherwise 0 m for molten silicate
// magma oceans and convective equilibrium lithosphere for pre-solidified or non-silicate surfaces.
double resolveInitialCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    bool isMoltenSilicateRegime
) noexcept;

// Advances conductive/convective crust thickness analytically via semigroup-exact Stefan cooling
// du/dt = 2*kappa*(1 - u/u_eq) (with u = d^2) when rheologically locked, or quadratic melt-back when molten.
double advanceCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double currentCrustThicknessMeters,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double deltaSeconds
) noexcept;

// Computes instantaneous conductive/convective geothermal heat flux q_geo = G * (T_m - T_s) [W / m^2].
double computeInstantaneousGeothermalFluxWattsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double crustThicknessMeters
) noexcept;

// Advances a single SCVT cell's coupled mantle reservoir, conductive crust, and surface enthalpy
// using unconditionally-stable exact exponential two-reservoir thermal exchange conserving total energy.
InteriorThermalStepResult advanceCellInteriorThermalExchange(
    const PlanetInteriorConfiguration& configuration,
    const material::MaterialProperties& surfaceMaterialProperties,
    double surfaceDepthMeters,
    double surfaceSpecificEnthalpyEquivalentKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double mantleTemperatureDeltaKelvin,
    double crustThicknessMeters,
    double radiogenicMantleDeltaTemperatureKelvin,
    double minimumSurfaceSpecificEnthalpyEquivalentKelvin,
    double maximumSurfaceSpecificEnthalpyEquivalentKelvin,
    double deltaSeconds
) noexcept;

} // namespace derivean::simulation::interior
