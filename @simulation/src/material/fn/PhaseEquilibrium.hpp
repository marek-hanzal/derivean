#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "material/type/MaterialProperties.hpp"
#include "material/type/PhaseEquilibriumState.hpp"

namespace derivean::simulation::material {

// Critical crystal packing fraction at which silicate mush locks into a rheologically rigid solid crust
// (Marsh 1981; Solomatov 2000; Costa et al. 2009; Lebrun et al. 2013).
inline constexpr double rheologicalLockupSolidFraction = 0.60;

// Resolves the canonical thermodynamic parent slot shared between CPU initialization/diagnostics and
// GPU material/PhaseEquilibrium.slang so Water<->Ice, SilicateMagma<->Basalt, and Rock<->MoltenRock
// preserve identical reference density, reference specific heat scale, and latent heat across phase changes.
MaterialIdentifier resolveThermodynamicMaterialIdentifier(MaterialIdentifier materialIdentifier) noexcept;

// Resolves the solid-phase counterpart for a phase-changing material (Water/Ice -> Ice,
// SilicateMagma -> Basalt, Rock/MoltenRock -> Rock) so solid sensible heat capacity stays distinct
// from the liquid parent slot (Feistel & Wagner 2006 for H2O Ice Ih; Schon 2015 for solid rocks).
MaterialIdentifier resolveSolidPhaseMaterialIdentifier(MaterialIdentifier materialIdentifier) noexcept;

// Dimensionless solid-to-reference isobaric specific heat ratio c_p,solid / c_p,reference
// (2097 / 4182 for H2O Ice Ih vs liquid Water; 1.0 when solid and liquid capacities match or no phase change).
double computeSolidSpecificHeatCapacityRatio(MaterialIdentifier materialIdentifier) noexcept;

// Latent heat of fusion expressed in reference temperature-equivalent Kelvin: L_f / c_p,reference.
double computeLatentTemperatureEquivalentKelvin(const MaterialProperties& properties) noexcept;

// Specific enthalpy at solidus, liquidus, and rheological lockup in reference-Kelvin-equivalent units (H /
// c_p,reference).
double computeSolidusSpecificEnthalpyEquivalentKelvin(MaterialIdentifier materialIdentifier) noexcept;
double computeLiquidusSpecificEnthalpyEquivalentKelvin(MaterialIdentifier materialIdentifier) noexcept;
double computeLockupSpecificEnthalpyEquivalentKelvin(MaterialIdentifier materialIdentifier) noexcept;

// Forward map from physical temperature T [K] to conserved piecewise specific enthalpy theta = H / c_p,reference
// [K-eq]:
//   - Solid  (T <= T_solidus):  theta = r_solid * T
//   - Mush   (T_sol..T_liq):    theta = theta_solidus + phi_m * (L_f / c_p,ref + 0.5 * (r_solid + 1) * (T_liq - T_sol))
//   - Liquid (T >= T_liquidus): theta = theta_liquidus + (T - T_liquidus)
double computeSpecificEnthalpyEquivalentKelvin(double temperatureKelvin,
                                               MaterialIdentifier materialIdentifier) noexcept;

// Exact invertible thermodynamic equilibration theta -> (T, solidFraction, meltFraction, phase-consistent lithology)
// per Lebrun et al. (2013) Section 2.2 equations 2-3. Retains original lithology while switching molten/solid phase.
PhaseEquilibriumState equilibratePhaseFromEnthalpy(double specificEnthalpyEquivalentKelvin,
                                                   MaterialIdentifier lithologyMaterialIdentifier) noexcept;

// Mobile liquid depth fraction [0..1] available for advection (vanishes cleanly at rheologicalLockupSolidFraction).
double computeMobileLiquidFraction(double solidFraction) noexcept;

// Einstein-Roscoe crystal-suspension dynamic viscosity ramp eta(T) * (1 - phi_s / phi_crit)^(-2.5)
// (Roscoe 1952; Costa et al. 2009), saturating at rigid solid viscosity above rheological lockup.
double computeSuspensionDynamicViscosityPascalSeconds(MaterialIdentifier lithologyMaterialIdentifier,
                                                      double temperatureKelvin, double solidFraction) noexcept;

} // namespace derivean::simulation::material
