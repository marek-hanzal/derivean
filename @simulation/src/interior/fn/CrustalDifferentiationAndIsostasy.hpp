#pragma once

#include "interior/type/CrustalIsostasyStepResult.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/type/MaterialIdentifier.hpp"

namespace derivean::simulation::interior {

// Returns exact volume-conserving two-endmember harmonic crustal bulk density [kg/m^3] from felsic
// mass fraction f in [0, 1]: 1/rho(f) = f/rho_felsic + (1-f)/rho_mantle (3300 -> 2958 Basalt @ 0.50 -> 2680 Granite; Schon 2015).
double computeCrustBulkDensityKilogramsPerCubicMeter(
    const PlanetInteriorConfiguration& configuration,
    double crustFelsicFraction
) noexcept;

// Returns initial areal mass [kg/m^2] of the upper-mantle source reservoir (rho_mantle * H_upper_mantle).
double computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial areal felsic-component mass [kg/m^2] of the primitive upper-mantle reservoir
// (f_m0 = 0.10 of upper-mantle mass so Shaw 1970 batch partitioning yields f_ext = 0.50 Basalt on fresh mantle).
double computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns log10 of solid-state creeping asthenosphere effective viscosity [log10(Pa*s)]
// via Frank-Kamenetskii temperature scaling, clamped to [18, 25] (solid creep, never lava; Solomatov 2000).
double computeAsthenosphereLog10ViscosityPascalSeconds(
    const PlanetInteriorConfiguration& configuration,
    double upperMantleTemperatureKelvin
) noexcept;

// Returns explicit mechanical/thermal lithosphere thickness [m] bounded by the lithospheric isotherm
// (~1473 K, Turcotte & Schubert 2014 Ch. 4), combining chemical crust and mechanically rigid upper mantle.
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

// Returns instantaneous Airy chemical + dynamic plume + thermal lithospheric isostatic elevation [m].
double computeIsostaticElevationMeters(
    const PlanetInteriorConfiguration& configuration,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction,
    double lithosphereThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept;

// Advances emergent magmatic differentiation, crust age, 3-layer thickness/viscosity separation, and
// incremental Airy + thermal isostatic topography over deltaSeconds (Airy 1855; Turcotte & Schubert 2014;
// Shaw 1970; McKenzie & Bickle 1988; Sleep 1990; Taylor & McLennan 1985; Hawkesworth & Kemp 2006).
// Applies deltaIsostaticElevation onto currentBedrockElevationMeters so pre-existing baseline topography
// is preserved (Audusse 2004 well-balanced). Mirrored identically in InteriorThermalCommon.slang.
CrustalIsostasyStepResult advanceCrustalDifferentiationAndIsostasy(
    const PlanetInteriorConfiguration& configuration,
    material::MaterialIdentifier primaryFluidMaterial,
    double previousConductiveLidThicknessMeters,
    double updatedConductiveLidThicknessMeters,
    double currentChemicalCrustThicknessMeters,
    double currentCrustFelsicFraction,
    double currentCrustAgeSeconds,
    double currentIsostaticElevationMeters,
    double currentBedrockElevationMeters,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double upperMantleTemperatureKelvin,
    double deltaSeconds,
    double currentMantleSourceMassDeltaKilogramsPerSquareMeter = 0.0,
    double currentMantleFelsicMassDeltaKilogramsPerSquareMeter = 0.0,
    double currentChemicalCrustMassKilogramsPerSquareMeter = -1.0
) noexcept;

} // namespace derivean::simulation::interior
