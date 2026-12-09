#pragma once

#include "cooling-channel/schema/CoolingChannelEnthalpyCurve.hpp"
#include "cooling-channel/schema/CoolingChannelMaterial.hpp"
#include "phase-change/fn/InvertThermalEnthalpyLoss.hpp"

namespace derivean::simulation::coolingChannel {

[[nodiscard]] constexpr CoolingChannelEnthalpyCurve prepareCoolingChannelEnthalpyCurve(
    const CoolingChannelMaterial& material) noexcept {
    const auto& phase = material.phase;
    const double heatCapacity = material.specificHeatCapacityJoulesPerKilogramKelvin;
    const double latentSlopeRatio = phaseChange::computeLatentEnthalpySlopeRatio(heatCapacity, phase);
    return {phase.solidusKelvin, heatCapacity,
        phaseChange::prepareEnthalpyLossInversion(phase.solidusKelvin, latentSlopeRatio, phase)};
}

[[nodiscard]] constexpr double temperatureFromSpecificEnthalpy(
    double enthalpy, const CoolingChannelEnthalpyCurve& curve) noexcept {
    return curve.solidusKelvin - phaseChange::temperatureDropFromEnthalpyLossEquivalentKelvin(
        -enthalpy / curve.specificHeatCapacityJoulesPerKilogramKelvin, curve.inversion);
}

[[nodiscard]] constexpr double temperatureFromSpecificEnthalpy(double enthalpy, const CoolingChannelMaterial& material) noexcept {
    return temperatureFromSpecificEnthalpy(enthalpy, prepareCoolingChannelEnthalpyCurve(material));
}

[[nodiscard]] constexpr double specificLiquidEnthalpy(double temperatureKelvin, const CoolingChannelMaterial& material) noexcept {
    return material.specificHeatCapacityJoulesPerKilogramKelvin * (temperatureKelvin - material.phase.solidusKelvin) +
        material.phase.fusionEnthalpyJoulesPerKilogram;
}

} // namespace derivean::simulation::coolingChannel
