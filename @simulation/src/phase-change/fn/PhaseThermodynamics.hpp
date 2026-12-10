#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

#include <algorithm>

namespace derivean::simulation::phaseChange {

[[nodiscard]] constexpr double computeMeltFraction(double temperatureKelvin,
                                                   const PhaseChangeProperties& properties) noexcept {
    return std::clamp((temperatureKelvin - properties.solidusKelvin) /
                          (properties.liquidusKelvin - properties.solidusKelvin),
                      0.0, 1.0);
}

[[nodiscard]] constexpr double computeLatentEnthalpySlopeRatio(double specificHeatCapacityJoulesPerKilogramKelvin,
                                                               const PhaseChangeProperties& properties) noexcept {
    return properties.fusionEnthalpyJoulesPerKilogram /
           (specificHeatCapacityJoulesPerKilogramKelvin * (properties.liquidusKelvin - properties.solidusKelvin));
}

[[nodiscard]] constexpr double computeLatentEnthalpyLossEquivalentKelvin(
    double initialTemperatureKelvin, double temperatureDropKelvin, double latentEnthalpySlopeRatio,
    const PhaseChangeProperties& properties) noexcept {
    // Work in temperature differences so a small drop inside the melting range keeps its precision.
    const double dropAtLiquidusKelvin = initialTemperatureKelvin - properties.liquidusKelvin;
    const double dropAtSolidusKelvin = initialTemperatureKelvin - properties.solidusKelvin;
    return latentEnthalpySlopeRatio * (std::clamp(temperatureDropKelvin, dropAtLiquidusKelvin, dropAtSolidusKelvin) -
                                       std::clamp(0.0, dropAtLiquidusKelvin, dropAtSolidusKelvin));
}

} // namespace derivean::simulation::phaseChange
