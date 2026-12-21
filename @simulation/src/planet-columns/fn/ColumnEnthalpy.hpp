#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planetColumns {

struct CrustThermalState {
    double temperatureKelvin = 0.0;
    double liquidFraction = 0.0;
};

struct CrustPhaseProperties {
    double specificHeatJoulesPerKilogramKelvin = basaltSpecificHeatCapacityJoulesPerKilogramKelvin;
    double latentHeatJoulesPerKilogram = basaltLatentHeatOfFusionJoulesPerKilogram;
    double solidusTemperatureKelvin = basaltSolidusTemperatureKelvin;
    double liquidusTemperatureKelvin = basaltLiquidusTemperatureKelvin;
};

// Composition-blended crustal phase properties from credited basalt, felsic, and metallic iron EOS catalog.
// Intentional simplification: linear mass-fraction mixture replaces full multi-component MELTS phase equilibria
// (Ghiorso & Sack 1995), preserving exact closed-form invertible enthalpy e(T) <-> T(e) across basalt..granite..iron.
// Metallic iron remains solid across the silicate solidus..liquidus window [1320..1520 K] (iron melts at 1811 K),
// contributing its exact EOS heat capacity c_p,Fe without fabricating spurious silicate latent heat.
[[nodiscard]] inline CrustPhaseProperties computeCrustPhaseProperties(double felsicMassFraction = 0.0,
                                                                      double ironMassFraction = 0.0) noexcept {
    const double iron = std::clamp(ironMassFraction, 0.0, 1.0);
    const double silicate = std::max(0.0, 1.0 - iron);
    const double felsic = std::clamp(felsicMassFraction, 0.0, silicate);
    const double basalt = std::max(0.0, silicate - felsic);
    const double felsicShareOfSilicate = silicate > 0.0 ? std::clamp(felsic / silicate, 0.0, 1.0) : 0.0;
    const double basaltShareOfSilicate = 1.0 - felsicShareOfSilicate;
    const double solidusKelvin = silicate > 0.0
                                     ? (basaltShareOfSilicate * basaltSolidusTemperatureKelvin +
                                        felsicShareOfSilicate * felsicSolidusTemperatureKelvin)
                                     : thermodynamics::ironEquationOfState.solidus.referenceTemperatureKelvin;
    const double liquidusKelvin = silicate > 0.0
                                      ? (basaltShareOfSilicate * basaltLiquidusTemperatureKelvin +
                                         felsicShareOfSilicate * felsicLiquidusTemperatureKelvin)
                                      : (thermodynamics::ironEquationOfState.solidus.referenceTemperatureKelvin +
                                         thermodynamics::ironEquationOfState.meltingBandKelvin);
    return CrustPhaseProperties{
        .specificHeatJoulesPerKilogramKelvin = basalt * basaltSpecificHeatCapacityJoulesPerKilogramKelvin +
                                               felsic * felsicSpecificHeatCapacityJoulesPerKilogramKelvin +
                                               iron * coreSpecificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatJoulesPerKilogram =
            basalt * basaltLatentHeatOfFusionJoulesPerKilogram + felsic * felsicLatentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = solidusKelvin,
        .liquidusTemperatureKelvin = liquidusKelvin,
    };
}

// Exact monotonic piecewise-linear liquid fraction across [solidus, liquidus] using precomputed phase properties.
[[nodiscard]] inline double crustLiquidFractionWithProperties(double temperatureKelvin,
                                                              const CrustPhaseProperties& properties) noexcept {
    const double spanKelvin = properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin;
    if (!(spanKelvin > 0.0)) {
        return temperatureKelvin >= properties.solidusTemperatureKelvin ? 1.0 : 0.0;
    }
    return std::clamp((temperatureKelvin - properties.solidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
}

// Exact monotonic piecewise-linear liquid fraction across [solidus, liquidus].
[[nodiscard]] inline double crustLiquidFractionFromTemperature(double temperatureKelvin,
                                                               double felsicMassFraction = 0.0,
                                                               double ironMassFraction = 0.0) noexcept {
    return crustLiquidFractionWithProperties(temperatureKelvin,
                                             computeCrustPhaseProperties(felsicMassFraction, ironMassFraction));
}

// Exact crustal specific enthalpy e(T) = c_p * T + phi(T) * L_fusion [J/kg] using precomputed phase properties.
[[nodiscard]] inline double crustSpecificEnthalpyWithProperties(double temperatureKelvin,
                                                                const CrustPhaseProperties& properties) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double liquidFraction = crustLiquidFractionWithProperties(clampedTemperature, properties);
    return properties.specificHeatJoulesPerKilogramKelvin * clampedTemperature +
           liquidFraction * properties.latentHeatJoulesPerKilogram;
}

// Exact crustal specific enthalpy e(T) = c_p * T + phi(T) * L_fusion [J/kg].
[[nodiscard]] inline double crustSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin,
                                                                   double felsicMassFraction = 0.0,
                                                                   double ironMassFraction = 0.0) noexcept {
    return crustSpecificEnthalpyWithProperties(temperatureKelvin,
                                               computeCrustPhaseProperties(felsicMassFraction, ironMassFraction));
}

// Exact closed-form inverse T(e), phi(e) for e(T) = c_p * T + phi(T) * L_fusion using precomputed phase properties.
[[nodiscard]] inline CrustThermalState invertCrustSpecificEnthalpyWithProperties(
    double specificEnthalpyJoulesPerKilogram, const CrustPhaseProperties& properties) noexcept {
    if (!(specificEnthalpyJoulesPerKilogram > 0.0) || !std::isfinite(specificEnthalpyJoulesPerKilogram)) {
        return {0.0, 0.0};
    }
    const double solidusEnthalpy = properties.specificHeatJoulesPerKilogramKelvin * properties.solidusTemperatureKelvin;
    const double liquidusEnthalpy =
        properties.specificHeatJoulesPerKilogramKelvin * properties.liquidusTemperatureKelvin +
        properties.latentHeatJoulesPerKilogram;

    if (specificEnthalpyJoulesPerKilogram <= solidusEnthalpy) {
        return {specificEnthalpyJoulesPerKilogram / properties.specificHeatJoulesPerKilogramKelvin, 0.0};
    }
    if (specificEnthalpyJoulesPerKilogram >= liquidusEnthalpy) {
        return {(specificEnthalpyJoulesPerKilogram - properties.latentHeatJoulesPerKilogram) /
                    properties.specificHeatJoulesPerKilogramKelvin,
                1.0};
    }

    const double spanKelvin = properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin;
    const double effectiveSpecificHeat =
        properties.specificHeatJoulesPerKilogramKelvin + properties.latentHeatJoulesPerKilogram / spanKelvin;
    const double temperatureKelvin = properties.solidusTemperatureKelvin +
                                     (specificEnthalpyJoulesPerKilogram - solidusEnthalpy) / effectiveSpecificHeat;
    const double liquidFraction =
        std::clamp((temperatureKelvin - properties.solidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
    return {temperatureKelvin, liquidFraction};
}

// Exact closed-form inverse T(e), phi(e) for e(T) = c_p * T + phi(T) * L_fusion.
[[nodiscard]] inline CrustThermalState invertCrustSpecificEnthalpy(double specificEnthalpyJoulesPerKilogram,
                                                                   double felsicMassFraction = 0.0,
                                                                   double ironMassFraction = 0.0) noexcept {
    return invertCrustSpecificEnthalpyWithProperties(specificEnthalpyJoulesPerKilogram,
                                                     computeCrustPhaseProperties(felsicMassFraction, ironMassFraction));
}

// Planet-scaled whole-mantle adiabatic temperature rise Delta T_ad = T_p * (exp(0.65 * alpha_0 * g * D_m / c_p) - 1)
// (replaces full pressure-integrated Anderson-Gruneisen adiabat; scales cleanly across terrestrial masses).
[[nodiscard]] inline double computeMantleAdiabaticTemperatureRiseKelvin(double upperMantlePotentialTemperatureKelvin,
                                                                        double surfaceGravityMetersPerSecondSquared,
                                                                        double mantleDepthMeters) noexcept {
    const double exponent =
        std::clamp(mantleAdiabatCompressionReductionFactor * mantleThermalExpansionCoefficientPerKelvin *
                       std::max(surfaceGravityMetersPerSecondSquared, 0.0) * std::max(mantleDepthMeters, 0.0) /
                       mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
                   0.0, 2.5);
    return std::max(upperMantlePotentialTemperatureKelvin, 0.0) * std::expm1(exponent);
}

} // namespace derivean::simulation::planetColumns
