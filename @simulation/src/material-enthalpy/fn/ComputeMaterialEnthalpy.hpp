#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::materialEnthalpy {

// At an isothermal transition either limiting enthalpy is admissible. A caller inverting
// enthalpy supplies the liquid fraction at that temperature from the energy balance.
[[nodiscard]] constexpr double equilibriumMeltFraction(
    const MaterialEnthalpyProperties& properties,
    double temperatureKelvin,
    double isothermalMeltFraction = 0.0
) noexcept {
    const auto& fusion = properties.fusion;
    if (temperatureKelvin < fusion.solidusKelvin) {
        return 0.0;
    }
    if (temperatureKelvin > fusion.liquidusKelvin) {
        return 1.0;
    }
    if (fusion.solidusKelvin == fusion.liquidusKelvin) {
        return isothermalMeltFraction;
    }
    return phaseChange::computeMeltFraction(temperatureKelvin, fusion);
}

[[nodiscard]] constexpr double computeMaterialLatentEnthalpyJoulesPerKilogram(
    const MaterialEnthalpyProperties& properties, double meltFraction
) noexcept {
    return properties.fusion.fusionEnthalpyJoulesPerKilogram * meltFraction;
}

[[nodiscard]] constexpr double computeMaterialSensibleEnthalpyJoulesPerKilogram(
    const MaterialEnthalpyProperties& properties,
    double temperatureKelvin,
    double referenceTemperatureKelvin
) noexcept {
    const auto& fusion = properties.fusion;
    const double solidTemperatureSpan = std::min(temperatureKelvin, fusion.solidusKelvin) - referenceTemperatureKelvin;
    const double partialTemperatureSpan = std::clamp(temperatureKelvin, fusion.solidusKelvin, fusion.liquidusKelvin) -
        fusion.solidusKelvin;
    const double liquidTemperatureSpan = std::max(0.0, temperatureKelvin - fusion.liquidusKelvin);
    const double partialSpecificHeat = std::midpoint(properties.solidSpecificHeatJoulesPerKilogramKelvin,
        properties.liquidSpecificHeatJoulesPerKilogramKelvin);
    return properties.solidSpecificHeatJoulesPerKilogramKelvin * solidTemperatureSpan +
        partialSpecificHeat * partialTemperatureSpan + properties.liquidSpecificHeatJoulesPerKilogramKelvin * liquidTemperatureSpan;
}

} // namespace derivean::simulation::materialEnthalpy
