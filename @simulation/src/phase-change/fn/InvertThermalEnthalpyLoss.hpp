#pragma once

#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "phase-change/schema/EnthalpyLossInversion.hpp"

namespace derivean::simulation::phaseChange {

[[nodiscard]] constexpr EnthalpyLossInversion prepareEnthalpyLossInversion(
    double referenceTemperatureKelvin, double latentEnthalpySlopeRatio, const PhaseChangeProperties& properties) noexcept {
    const double dropAtLiquidus = referenceTemperatureKelvin - properties.liquidusKelvin;
    const double dropAtSolidus = referenceTemperatureKelvin - properties.solidusKelvin;
    const double latentAtLiquidus = computeLatentEnthalpyLossEquivalentKelvin(
        referenceTemperatureKelvin, dropAtLiquidus, latentEnthalpySlopeRatio, properties);
    const double latentAtSolidus = computeLatentEnthalpyLossEquivalentKelvin(
        referenceTemperatureKelvin, dropAtSolidus, latentEnthalpySlopeRatio, properties);
    return {dropAtLiquidus, latentAtLiquidus, latentAtSolidus, dropAtLiquidus + latentAtLiquidus,
        dropAtSolidus + latentAtSolidus, 1.0 + latentEnthalpySlopeRatio};
}

// Invert sensible-plus-latent enthalpy loss divided by the sensible heat capacity.
[[nodiscard]] constexpr double temperatureDropFromEnthalpyLossEquivalentKelvin(
    double enthalpyLossEquivalentKelvin, const EnthalpyLossInversion& inversion) noexcept {
    if (enthalpyLossEquivalentKelvin <= inversion.lossAtLiquidusKelvin) {
        return enthalpyLossEquivalentKelvin - inversion.latentAtLiquidusKelvin;
    }
    if (enthalpyLossEquivalentKelvin >= inversion.lossAtSolidusKelvin) {
        return enthalpyLossEquivalentKelvin - inversion.latentAtSolidusKelvin;
    }
    return inversion.dropAtLiquidusKelvin +
        (enthalpyLossEquivalentKelvin - inversion.lossAtLiquidusKelvin) / inversion.mushyHeatCapacityRatio;
}

[[nodiscard]] constexpr double temperatureDropFromEnthalpyLossEquivalentKelvin(double referenceTemperatureKelvin,
    double enthalpyLossEquivalentKelvin, double latentEnthalpySlopeRatio, const PhaseChangeProperties& properties) noexcept {
    return temperatureDropFromEnthalpyLossEquivalentKelvin(enthalpyLossEquivalentKelvin,
        prepareEnthalpyLossInversion(referenceTemperatureKelvin, latentEnthalpySlopeRatio, properties));
}

} // namespace derivean::simulation::phaseChange
