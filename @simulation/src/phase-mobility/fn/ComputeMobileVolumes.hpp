#pragma once

#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"
#include "phase-mobility/schema/MobileVolumes.hpp"

namespace derivean::simulation::phaseMobility {

[[nodiscard]] constexpr MobileVolumes computeMobileVolumes(
    double dispersedVolumeFraction, mixtureCooling::MixtureEquilibrium equilibrium,
    const materialEnthalpy::MaterialEnthalpyProperties& dispersed, const materialEnthalpy::MaterialEnthalpyProperties& carrier
) noexcept {
    const double dispersedLiquid = materialEnthalpy::equilibriumMeltFraction(
        dispersed, equilibrium.temperatureKelvin, equilibrium.isothermalMeltFraction);
    const double carrierLiquid = materialEnthalpy::equilibriumMeltFraction(
        carrier, equilibrium.temperatureKelvin, equilibrium.isothermalMeltFraction);
    return {dispersedVolumeFraction * dispersedLiquid, (1.0 - dispersedVolumeFraction) * carrierLiquid};
}

} // namespace derivean::simulation::phaseMobility
