#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "material/type/MaterialProperties.hpp"
#include "material/type/PhaseEquilibriumState.hpp"

namespace derivean::simulation::material {

// Critical crystal packing fraction at which silicate mush locks into a rheologically rigid solid crust
// (Marsh 1981; Solomatov 2000; Costa et al. 2009; Lebrun et al. 2013).
inline constexpr double rheologicalLockupSolidFraction = 0.60;

// Resolves the canonical thermodynamic parent slot shared between CPU initialization/diagnostics and
// GPU PhaseEquilibriumCommon.slang so Water<->Ice, SilicateMagma<->Basalt, and Rock<->MoltenRock
// preserve identical reference density, specific heat capacity, and latent heat across phase changes.
MaterialIdentifier resolveThermodynamicMaterialIdentifier(MaterialIdentifier materialIdentifier) noexcept;

// Latent heat of fusion expressed in temperature-equivalent Kelvin: L_f / c_p.
double computeLatentTemperatureEquivalentKelvin(const MaterialProperties& properties) noexcept;

// Forward map from physical temperature T [K] to conserved specific enthalpy theta = T + phi_m * (L_f / c_p) [K].
double computeSpecificEnthalpyEquivalentKelvin(
    double temperatureKelvin,
    MaterialIdentifier materialIdentifier
) noexcept;

// Exact invertible thermodynamic equilibration theta -> (T, solidFraction, meltFraction, phase-consistent lithology)
// per Lebrun et al. (2013) Section 2.2 equations 2-3. Retains original lithology while switching molten/solid phase.
PhaseEquilibriumState equilibratePhaseFromEnthalpy(
    double specificEnthalpyEquivalentKelvin,
    MaterialIdentifier lithologyMaterialIdentifier
) noexcept;

// Mobile liquid depth fraction [0..1] available for advection (vanishes cleanly at rheologicalLockupSolidFraction).
double computeMobileLiquidFraction(double solidFraction) noexcept;

// Einstein-Roscoe crystal-suspension dynamic viscosity ramp eta(T) * (1 - phi_s / phi_crit)^(-2.5)
// (Roscoe 1952; Costa et al. 2009), saturating at rigid solid viscosity above rheological lockup.
double computeSuspensionDynamicViscosityPascalSeconds(
    MaterialIdentifier lithologyMaterialIdentifier,
    double temperatureKelvin,
    double solidFraction
) noexcept;

} // namespace derivean::simulation::material
