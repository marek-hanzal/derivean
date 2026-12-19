#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planetColumns {

struct CrustThermalState {
    double temperatureKelvin = 0.0;
    double liquidFraction = 0.0;
};

// Exact monotonic piecewise-linear liquid fraction across [solidus, liquidus].
[[nodiscard]] inline double crustLiquidFractionFromTemperature(double temperatureKelvin) noexcept {
    const double spanKelvin = crustLiquidusTemperatureKelvin - crustSolidusTemperatureKelvin;
    if (!(spanKelvin > 0.0)) {
        return temperatureKelvin >= crustSolidusTemperatureKelvin ? 1.0 : 0.0;
    }
    return std::clamp((temperatureKelvin - crustSolidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
}

// Exact crustal specific enthalpy e(T) = c_p * T + phi(T) * L_fusion [J/kg].
[[nodiscard]] inline double crustSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double liquidFraction = crustLiquidFractionFromTemperature(clampedTemperature);
    return crustSpecificHeatCapacityJoulesPerKilogramKelvin * clampedTemperature +
           liquidFraction * crustLatentHeatOfFusionJoulesPerKilogram;
}

// Exact closed-form inverse T(e), phi(e) for e(T) = c_p * T + phi(T) * L_fusion.
[[nodiscard]] inline CrustThermalState invertCrustSpecificEnthalpy(double specificEnthalpyJoulesPerKilogram) noexcept {
    if (!(specificEnthalpyJoulesPerKilogram > 0.0) || !std::isfinite(specificEnthalpyJoulesPerKilogram)) {
        return {0.0, 0.0};
    }
    const double solidusEnthalpy = crustSpecificHeatCapacityJoulesPerKilogramKelvin * crustSolidusTemperatureKelvin;
    const double liquidusEnthalpy = crustSpecificHeatCapacityJoulesPerKilogramKelvin * crustLiquidusTemperatureKelvin +
                                    crustLatentHeatOfFusionJoulesPerKilogram;

    if (specificEnthalpyJoulesPerKilogram <= solidusEnthalpy) {
        return {specificEnthalpyJoulesPerKilogram / crustSpecificHeatCapacityJoulesPerKilogramKelvin, 0.0};
    }
    if (specificEnthalpyJoulesPerKilogram >= liquidusEnthalpy) {
        return {(specificEnthalpyJoulesPerKilogram - crustLatentHeatOfFusionJoulesPerKilogram) /
                    crustSpecificHeatCapacityJoulesPerKilogramKelvin,
                1.0};
    }

    const double spanKelvin = crustLiquidusTemperatureKelvin - crustSolidusTemperatureKelvin;
    const double effectiveSpecificHeat =
        crustSpecificHeatCapacityJoulesPerKilogramKelvin + crustLatentHeatOfFusionJoulesPerKilogram / spanKelvin;
    const double temperatureKelvin =
        crustSolidusTemperatureKelvin + (specificEnthalpyJoulesPerKilogram - solidusEnthalpy) / effectiveSpecificHeat;
    const double liquidFraction =
        std::clamp((temperatureKelvin - crustSolidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
    return {temperatureKelvin, liquidFraction};
}

} // namespace derivean::simulation::planetColumns
