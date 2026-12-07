#pragma once

#include "interior/type/InteriorThermalStepResult.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/type/MaterialProperties.hpp"

namespace derivean::simulation::interior {

// Returns total BSE mantle areal heat capacity C_tot = rho_m * c_p,m * H_m [J / (m^2 * K)].
double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns true when 2-layer Rayleigh-Benard mantle convection is active (splits C_tot into f_u and 1 - f_u).
bool isTwoLayerMantleConvectionActive(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns active upper-mantle heat capacity fraction f_u in (0, 1] (1.0 in 1-layer homogeneous mode).
double computeActiveUpperMantleHeatCapacityFraction(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns active upper-mantle areal heat capacity C_u = f_u * C_tot [J / (m^2 * K)].
double computeActiveUpperMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial reference temperature [K] of the upper asthenosphere (T_m0 + offset in 2-layer mode, T_m0 in 1-layer).
double computeUpperMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial reference temperature [K] of the deep lower mantle so f_u*T_u0 + (1-f_u)*T_l0 == T_m0 identically.
double computeLowerMantleInitialReferenceTemperatureKelvin(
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

// Returns strictly antisymmetric orthogonal Voronoi-Delaunay passive lateral diffusive flux [K * m^2 / s]
// from cell 1 to cell 2 with per-edge explicit stability clamping (conserves area-weighted scalar sum identically).
double computePassiveMantleEdgeDiffusiveFlux(
    double diffusivitySquareMetersPerSecond,
    double firstScalarKelvin,
    double secondScalarKelvin,
    double edgeLengthMeters,
    double centerDistanceMeters,
    double minimumIncidentCellAreaSquareMeters,
    double deltaSeconds
) noexcept;

// Advances unconditionally-stable Helmholtz lateral-inhibition relaxation for broadUpperMantleDeltaKelvin
// toward upperMantleDeltaKelvin over scale broadInhibitionLengthMeters (Turing 1952; Schubert et al. 2001).
double advanceBroadInhibitionRelaxationKelvin(
    const PlanetInteriorConfiguration& configuration,
    double broadUpperMantleDeltaKelvin,
    double upperMantleDeltaKelvin,
    double deltaSeconds
) noexcept;

// Returns the physical Rayleigh number prefactor (rho_m * g * alpha * H_u^3) / (kappa_m * eta_ref) [1 / K]
// for the upper convecting mantle layer (Rayleigh 1916; Chandrasekhar 1961; Turcotte & Schubert 2014).
// Evaluates strictly to 0.0 when gravity g <= 0 or layer thickness / expansivity vanish.
double computeMantleRayleighPrefactorPerKelvin(
    const PlanetInteriorConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept;

// Advances exact energy-conserving vertical Rayleigh-Benard plume conduit exchange between the lower
// convecting mantle (1 - f_u) and upper asthenosphere (f_u) when the local Rayleigh number
// Ra_loc(g, alpha, DeltaT_vert, H_u, kappa_m, eta(T_u)) exceeds Ra_c (Rayleigh 1916; Chandrasekhar 1961;
// Turing 1952). Amplifies arbitrarily small positive buoyancy crests linearly above Ra_c and guarantees
// f_u * dT_u + (1 - f_u) * dT_l == 0 identically.
void advanceTwoLayerRayleighBenardVerticalExchange(
    const PlanetInteriorConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared,
    double& upperMantleDeltaKelvin,
    double& lowerMantleDeltaKelvin,
    double broadUpperMantleDeltaKelvin,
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
