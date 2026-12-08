#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/type/MaterialIdentifier.hpp"

namespace derivean::simulation::interior {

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
