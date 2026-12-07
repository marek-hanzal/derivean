#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/type/MaterialIdentifier.hpp"

namespace derivean::simulation::interior {

// Static interior property formulas, initial-state seeding helpers, and GPU uniform evaluators.
// All time evolution runs strictly on the GPU (@render/shader/simulation/InteriorThermalCommon.slang).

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

// Returns exact mantle temperature increment [K] from 4-isotope radiogenic decay over [t0, t0 + dt]
// for GPU uniform packing.
double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept;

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

// Returns exact volume-conserving two-endmember harmonic crustal bulk density [kg/m^3] from felsic
// mass fraction f in [0, 1]: 1/rho(f) = f/rho_felsic + (1-f)/rho_mantle (Schon 2015).
double computeCrustBulkDensityKilogramsPerCubicMeter(
    const PlanetInteriorConfiguration& configuration,
    double crustFelsicFraction
) noexcept;

// Returns initial areal mass [kg/m^2] of the upper-mantle source reservoir (rho_mantle * H_upper_mantle).
double computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial areal felsic-component mass [kg/m^2] of the primitive upper-mantle reservoir (Shaw 1970).
double computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns log10 of solid-state creeping asthenosphere effective viscosity [log10(Pa*s)]
// via Frank-Kamenetskii temperature scaling, clamped to [18, 25] (Solomatov 2000).
double computeAsthenosphereLog10ViscosityPascalSeconds(
    const PlanetInteriorConfiguration& configuration,
    double upperMantleTemperatureKelvin
) noexcept;

// Returns explicit mechanical/thermal lithosphere thickness [m] bounded by the lithospheric isotherm
// (~1473 K, Turcotte & Schubert 2014 Ch. 4).
double computeMechanicalLithosphereThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double conductiveLidThicknessMeters,
    double chemicalCrustThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept;

// Resolves solid crustal rock lithology from chemical crust maturity & felsic differentiation
// (Peridotite -> Basalt -> Granite) for silicate worlds while leaving non-silicate worlds untouched.
material::MaterialIdentifier resolveDifferentiatedCrustLithology(
    material::MaterialIdentifier primaryFluidMaterial,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction
) noexcept;

// Returns instantaneous Airy chemical + dynamic plume + thermal lithospheric isostatic elevation [m] (Airy 1855).
double computeIsostaticElevationMeters(
    const PlanetInteriorConfiguration& configuration,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction,
    double lithosphereThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept;

} // namespace derivean::simulation::interior
