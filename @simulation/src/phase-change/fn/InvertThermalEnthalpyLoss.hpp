#pragma once

#include "phase-change/fn/PhaseThermodynamics.hpp"

namespace derivean::simulation::phaseChange {

// Invert sensible-plus-latent enthalpy loss divided by the sensible heat capacity.
[[nodiscard]] constexpr double temperatureDropFromEnthalpyLossEquivalentKelvin(double referenceTemperatureKelvin,
    double enthalpyLossEquivalentKelvin, double latentEnthalpySlopeRatio, const PhaseChangeProperties& properties) noexcept {
    const double dropAtLiquidus = referenceTemperatureKelvin - properties.liquidusKelvin;
    const double dropAtSolidus = referenceTemperatureKelvin - properties.solidusKelvin;
    const double latentAtLiquidus = computeLatentEnthalpyLossEquivalentKelvin(
        referenceTemperatureKelvin, dropAtLiquidus, latentEnthalpySlopeRatio, properties);
    const double latentAtSolidus = computeLatentEnthalpyLossEquivalentKelvin(
        referenceTemperatureKelvin, dropAtSolidus, latentEnthalpySlopeRatio, properties);
    const double lossAtLiquidus = dropAtLiquidus + latentAtLiquidus;
    if (enthalpyLossEquivalentKelvin <= lossAtLiquidus) {
        return enthalpyLossEquivalentKelvin - latentAtLiquidus;
    }
    if (enthalpyLossEquivalentKelvin >= dropAtSolidus + latentAtSolidus) {
        return enthalpyLossEquivalentKelvin - latentAtSolidus;
    }
    return dropAtLiquidus + (enthalpyLossEquivalentKelvin - lossAtLiquidus) / (1.0 + latentEnthalpySlopeRatio);
}

} // namespace derivean::simulation::phaseChange
