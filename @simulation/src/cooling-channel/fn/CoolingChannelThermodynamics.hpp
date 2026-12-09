#pragma once

#include "cooling-channel/schema/CoolingChannelMaterial.hpp"
#include "phase-change/fn/InvertThermalEnthalpyLoss.hpp"

namespace derivean::simulation::coolingChannel {

[[nodiscard]] constexpr double temperatureFromSpecificEnthalpy(double enthalpy, const CoolingChannelMaterial& material) noexcept {
    const auto& phase = material.phase;
    const double heatCapacity = material.specificHeatCapacityJoulesPerKilogramKelvin;
    const double latentSlopeRatio = phaseChange::computeLatentEnthalpySlopeRatio(heatCapacity, phase);
    return phase.solidusKelvin - phaseChange::temperatureDropFromEnthalpyLossEquivalentKelvin(
        phase.solidusKelvin, -enthalpy / heatCapacity, latentSlopeRatio, phase);
}

[[nodiscard]] constexpr double specificLiquidEnthalpy(double temperatureKelvin, const CoolingChannelMaterial& material) noexcept {
    return material.specificHeatCapacityJoulesPerKilogramKelvin * (temperatureKelvin - material.phase.solidusKelvin) +
        material.phase.fusionEnthalpyJoulesPerKilogram;
}

} // namespace derivean::simulation::coolingChannel
