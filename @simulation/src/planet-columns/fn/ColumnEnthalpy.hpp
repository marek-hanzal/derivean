#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planetColumns {

// Reference upper-mantle pressure (3 GPa, ~90 km lithosphere base; Katz, Spiegelman & Langmuir 2003) anchoring bulk
// mantle peridotite solidus (~1703 K) and liquidus (~2217 K) for magma-ocean fusion latent heat & crystallization.
inline constexpr double upperMantlePhaseReferencePressurePascals = 3.0e9;

struct CrustThermalState {
    double temperatureKelvin = 0.0;
    double liquidFraction = 0.0;
};

struct MantleThermalState {
    double temperatureKelvin = 0.0;
    double liquidFraction = 0.0;
};

struct CrustPhaseProperties {
    double specificHeatJoulesPerKilogramKelvin = basaltSpecificHeatCapacityJoulesPerKilogramKelvin;
    double latentHeatJoulesPerKilogram = basaltLatentHeatOfFusionJoulesPerKilogram;
    double solidusTemperatureKelvin = basaltSolidusTemperatureKelvin;
    double liquidusTemperatureKelvin = basaltLiquidusTemperatureKelvin;
};

struct MantlePhaseProperties {
    double specificHeatJoulesPerKilogramKelvin = mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    double latentHeatJoulesPerKilogram = thermodynamics::forsteriteEquationOfState.latentHeatOfFusionJoulesPerKilogram;
    double solidusTemperatureKelvin = 1703.0;
    double liquidusTemperatureKelvin = 2217.0;
};

// Composition-blended crustal phase properties from credited basalt, felsic, and metallic iron EOS catalog.
// Intentional simplification: linear mass-fraction mixture replaces full multi-component MELTS phase equilibria
// (Ghiorso & Sack 1995), preserving exact closed-form invertible enthalpy e(T) <-> T(e) across basalt..granite..iron
// including metallic iron's exact fusion latent heat (247 kJ/kg) and melting interval [1811, 1861] K.
[[nodiscard]] inline CrustPhaseProperties computeCrustPhaseProperties(double felsicMassFraction = 0.0,
                                                                      double ironMassFraction = 0.0) noexcept {
    const double iron = std::clamp(ironMassFraction, 0.0, 1.0);
    const double silicate = std::max(0.0, 1.0 - iron);
    const double felsic = std::clamp(felsicMassFraction, 0.0, silicate);
    const double basalt = std::max(0.0, silicate - felsic);
    const double ironSolidusKelvin = thermodynamics::ironEquationOfState.solidus.referenceTemperatureKelvin;
    const double ironLiquidusKelvin = ironSolidusKelvin + thermodynamics::ironEquationOfState.meltingBandKelvin;
    const double solidusKelvin =
        basalt * basaltSolidusTemperatureKelvin + felsic * felsicSolidusTemperatureKelvin + iron * ironSolidusKelvin;
    const double liquidusKelvin =
        basalt * basaltLiquidusTemperatureKelvin + felsic * felsicLiquidusTemperatureKelvin + iron * ironLiquidusKelvin;
    return CrustPhaseProperties{
        .specificHeatJoulesPerKilogramKelvin = basalt * basaltSpecificHeatCapacityJoulesPerKilogramKelvin +
                                               felsic * felsicSpecificHeatCapacityJoulesPerKilogramKelvin +
                                               iron * coreSpecificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatJoulesPerKilogram = basalt * basaltLatentHeatOfFusionJoulesPerKilogram +
                                       felsic * felsicLatentHeatOfFusionJoulesPerKilogram +
                                       iron * thermodynamics::ironEquationOfState.latentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = solidusKelvin,
        .liquidusTemperatureKelvin = liquidusKelvin,
    };
}

// Cached upper-mantle peridotite phase properties evaluated from credited forsteriteEquationOfState at 3 GPa.
[[nodiscard]] inline const MantlePhaseProperties& upperMantlePhaseProperties() noexcept {
    static const MantlePhaseProperties properties{
        .specificHeatJoulesPerKilogramKelvin = mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatJoulesPerKilogram = thermodynamics::forsteriteEquationOfState.latentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = thermodynamics::solidusTemperatureKelvin(thermodynamics::forsteriteEquationOfState,
                                                                             upperMantlePhaseReferencePressurePascals),
        .liquidusTemperatureKelvin = thermodynamics::liquidusTemperatureKelvin(
            thermodynamics::forsteriteEquationOfState, upperMantlePhaseReferencePressurePascals),
    };
    return properties;
}

// Exact monotonic piecewise-linear upper-mantle liquid fraction across [solidus_3GPa, liquidus_3GPa].
[[nodiscard]] inline double mantleLiquidFractionFromTemperature(double temperatureKelvin) noexcept {
    const auto& properties = upperMantlePhaseProperties();
    const double spanKelvin = properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin;
    if (!(spanKelvin > 0.0)) {
        return temperatureKelvin >= properties.solidusTemperatureKelvin ? 1.0 : 0.0;
    }
    return std::clamp((temperatureKelvin - properties.solidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
}

// Exact upper-mantle specific enthalpy e_m(T) = c_p,m * T + phi_m(T) * L_m [J/kg] (collapses identically to c_p,m * T
// below the 3 GPa peridotite solidus ~1703 K, and includes full 450 kJ/kg fusion latent heat across magma-ocean melt).
[[nodiscard]] inline double mantleSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    const auto& properties = upperMantlePhaseProperties();
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double liquidFraction = mantleLiquidFractionFromTemperature(clampedTemperature);
    return properties.specificHeatJoulesPerKilogramKelvin * clampedTemperature +
           liquidFraction * properties.latentHeatJoulesPerKilogram;
}

// Piecewise-constant tangent specific heat de_m/dT [J/(kg*K)] for implicit Newton thermal solves.
[[nodiscard]] inline double mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(
    double temperatureKelvin) noexcept {
    const auto& properties = upperMantlePhaseProperties();
    if (temperatureKelvin > properties.solidusTemperatureKelvin &&
        temperatureKelvin < properties.liquidusTemperatureKelvin) {
        const double spanKelvin =
            std::max(properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin, 1.0);
        return properties.specificHeatJoulesPerKilogramKelvin + properties.latentHeatJoulesPerKilogram / spanKelvin;
    }
    return properties.specificHeatJoulesPerKilogramKelvin;
}

// Exact closed-form inverse T_m(e_m), phi_m(e_m) for e_m(T_m) = c_p,m * T_m + phi_m(T_m) * L_m.
[[nodiscard]] inline MantleThermalState invertMantleSpecificEnthalpy(
    double specificEnthalpyJoulesPerKilogram) noexcept {
    if (!(specificEnthalpyJoulesPerKilogram > 0.0) || !std::isfinite(specificEnthalpyJoulesPerKilogram)) {
        return {0.0, 0.0};
    }
    const auto& properties = upperMantlePhaseProperties();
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

    const double spanKelvin = std::max(properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin, 1.0);
    const double effectiveSpecificHeat =
        properties.specificHeatJoulesPerKilogramKelvin + properties.latentHeatJoulesPerKilogram / spanKelvin;
    const double temperatureKelvin = properties.solidusTemperatureKelvin +
                                     (specificEnthalpyJoulesPerKilogram - solidusEnthalpy) / effectiveSpecificHeat;
    const double liquidFraction =
        std::clamp((temperatureKelvin - properties.solidusTemperatureKelvin) / spanKelvin, 0.0, 1.0);
    return {temperatureKelvin, liquidFraction};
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

// Post-magma-ocean rheological lock-up upper-mantle potential temperature [K] where 3 GPa peridotite drops through
// the Costa et al. (2009) crystal percolation transition (phi_c - 0.5 * transitionWidth = 0.36, ~1,888 K on Earth),
// anchoring post-quench core CMB superheat (Labrosse 2015; Nimmo 2015) and primordial mafic crust equilibrium
// (Herzberg, Condie & Korenaga 2010; Korenaga 2008).
[[nodiscard]] inline double computePostMagmaOceanMantleLockupTemperatureKelvin() noexcept {
    const auto& properties = upperMantlePhaseProperties();
    const double lockupLiquidFraction = std::clamp(thermodynamics::forsteriteEquationOfState.meltPercolationThreshold -
                                                       0.5 * rheology::defaultRheologicalTransitionWidth,
                                                   0.0, 1.0);
    return properties.solidusTemperatureKelvin +
           lockupLiquidFraction * (properties.liquidusTemperatureKelvin - properties.solidusTemperatureKelvin);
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
