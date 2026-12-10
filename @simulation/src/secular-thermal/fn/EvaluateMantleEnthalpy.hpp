#pragma once

#include "material/constant/ThermodynamicConstants.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/MantleLayerThermalParameters.hpp"
#include "secular-thermal/schema/MantleSurfaceExchangeParameters.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

// Smoothstep bulk-mantle melt fraction phi in [0, 1] across the effective solidus-liquidus interval.
[[nodiscard]] double computeMantleMeltFraction(double mantlePotentialTemperatureKelvin) noexcept;

// Specific column enthalpy per unit surface area including silicate sensible + latent heat [J/m^2].
[[nodiscard]] double computeMantleColumnEnthalpyJoulesPerSquareMeter(
    double mantlePotentialTemperatureKelvin, double mantleColumnMassKilogramsPerSquareMeter) noexcept;

// Exact inversion of computeMantleColumnEnthalpyJoulesPerSquareMeter via safeguarded Newton-bisection.
// Optional initialGuessKelvin accelerates convergence to 1-2 iterations when a nearby temperature is known.
[[nodiscard]] double invertMantleTemperatureFromEnthalpyKelvin(double mantleColumnEnthalpyJoulesPerSquareMeter,
                                                               double mantleColumnMassKilogramsPerSquareMeter,
                                                               double initialGuessKelvin = 0.0) noexcept;

// Exact derivative dH_col / dT_m [J/(m^2*K)] including silicate latent heat across [solidus, liquidus].
// Returns 0 below minimumPhysicalTemperatureKelvin where computeMantleColumnEnthalpyJoulesPerSquareMeter is clamped.
[[nodiscard]] inline double computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
    double mantlePotentialTemperatureKelvin, double mantleColumnMassKilogramsPerSquareMeter) noexcept {
    if (mantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        mantlePotentialTemperatureKelvin < minimumPhysicalTemperatureKelvin) {
        return 0.0;
    }
    const double sensibleCapacity =
        mantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    if (mantlePotentialTemperatureKelvin <= mantleEffectiveSolidusTemperatureKelvin ||
        mantlePotentialTemperatureKelvin >= mantleEffectiveLiquidusTemperatureKelvin) {
        return sensibleCapacity;
    }
    constexpr double span = mantleEffectiveLiquidusTemperatureKelvin - mantleEffectiveSolidusTemperatureKelvin;
    const double normalized = (mantlePotentialTemperatureKelvin - mantleEffectiveSolidusTemperatureKelvin) / span;
    const double meltDerivative = (6.0 * normalized * (1.0 - normalized)) / span;
    return sensibleCapacity +
           mantleColumnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram * meltDerivative;
}

// Smoothstep magma-ocean coupling weight in [0, 1] across rheological lockup [0.30, 0.55] (Solomatov 2000).
[[nodiscard]] inline double computeMagmaOceanCouplingWeight(double meltFraction) noexcept {
    const double normalized =
        std::clamp((meltFraction - magmaOceanCouplingLowerMeltFraction) /
                       (magmaOceanCouplingUpperMeltFraction - magmaOceanCouplingLowerMeltFraction),
                   0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Precomputes hoisted enthalpy-temperature conversion parameters for one silicate mantle layer.
[[nodiscard]] inline MantleLayerThermalParameters buildMantleLayerThermalParameters(
    double columnMassKilogramsPerSquareMeter) noexcept {
    const double sensibleCapacity =
        columnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    return MantleLayerThermalParameters{
        .columnMassKilogramsPerSquareMeter = columnMassKilogramsPerSquareMeter,
        .sensibleHeatCapacityJoulesPerSquareMeterKelvin = sensibleCapacity,
        .inverseSensibleHeatCapacitySquareMeterKelvinPerJoule = sensibleCapacity > 0.0 ? (1.0 / sensibleCapacity) : 0.0,
        .totalLatentHeatJoulesPerSquareMeter =
            columnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram,
        .solidusEnthalpyJoulesPerSquareMeter = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            mantleEffectiveSolidusTemperatureKelvin, columnMassKilogramsPerSquareMeter),
        .liquidusEnthalpyJoulesPerSquareMeter = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            mantleEffectiveLiquidusTemperatureKelvin, columnMassKilogramsPerSquareMeter),
    };
}

// Fast-path temperature inversion using linear branches outside [solidus, liquidus] and warm-started Newton in mush.
[[nodiscard]] inline double invertMantleLayerTemperatureFastKelvin(double enthalpyJoulesPerSquareMeter,
                                                                   const MantleLayerThermalParameters& layer,
                                                                   double warmGuessKelvin) noexcept {
    if (enthalpyJoulesPerSquareMeter <= layer.solidusEnthalpyJoulesPerSquareMeter) {
        return std::max(minimumPhysicalTemperatureKelvin,
                        enthalpyJoulesPerSquareMeter * layer.inverseSensibleHeatCapacitySquareMeterKelvinPerJoule);
    }
    if (enthalpyJoulesPerSquareMeter >= layer.liquidusEnthalpyJoulesPerSquareMeter) {
        return (enthalpyJoulesPerSquareMeter - layer.totalLatentHeatJoulesPerSquareMeter) *
               layer.inverseSensibleHeatCapacitySquareMeterKelvinPerJoule;
    }
    return invertMantleTemperatureFromEnthalpyKelvin(enthalpyJoulesPerSquareMeter,
                                                     layer.columnMassKilogramsPerSquareMeter, warmGuessKelvin);
}

// Precomputes hoisted single-owner constitutive coefficients for fixed (mantlePotentialTemperature, meltFraction).
[[nodiscard]] inline MantleSurfaceExchangeParameters buildMantleSurfaceExchangeParameters(
    double mantlePotentialTemperatureKelvin, double mantleMeltFraction) noexcept {
    const double clampedMelt = std::clamp(mantleMeltFraction, 0.0, 1.0);
    const double opticalDepth = magmaOceanVolatileOpticalDepth * clampedMelt * clampedMelt;
    const double radiativeTransmission = 1.0 / (1.0 + 0.75 * opticalDepth);

    // Arrhenius solid-state mantle convection (Korenaga 2008; Schubert, Turcotte & Olson 2001).
    const double safeMantleTemperature = std::max(mantlePotentialTemperatureKelvin, 300.0);
    constexpr double referenceDifference =
        solidMantleReferencePotentialTemperatureKelvin - solidMantleReferenceSurfaceTemperatureKelvin;
    const double arrheniusExponent =
        std::clamp(mantleActivationTemperatureKelvin *
                       (1.0 / solidMantleReferencePotentialTemperatureKelvin - 1.0 / safeMantleTemperature),
                   -30.0, 20.0);
    const double solidFluxPrefactor = solidMantleReferenceHeatFluxWattsPerSquareMeter *
                                      std::exp(solidMantleViscosityNusseltExponent * arrheniusExponent);

    // Turbulent magma-ocean convective coupling above the rheological lockup threshold (Solomatov 2000).
    const double magmaCouplingWeight = computeMagmaOceanCouplingWeight(clampedMelt);

    return MantleSurfaceExchangeParameters{
        .mantlePotentialTemperatureKelvin = mantlePotentialTemperatureKelvin,
        .radiativeCoefficientWattsPerSquareMeterKelvinFourth =
            bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            radiativeTransmission,
        .solidFluxPrefactorWattsPerSquareMeter = solidFluxPrefactor,
        .solidFluxExponent = 1.0 + solidMantleViscosityNusseltExponent,
        .inverseReferenceTemperatureDifferenceKelvin = 1.0 / referenceDifference,
        .magmaConvectiveSlopeWattsPerSquareMeterKelvin =
            magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin * magmaCouplingWeight,
    };
}

// Single-owner mantle-to-surface geothermal flux [W/m^2] and optional -dq/dT_surface >= 0 from hoisted parameters.
[[nodiscard]] inline double evaluateMantleGeothermalHeatFlux(
    const MantleSurfaceExchangeParameters& parameters, double surfaceTemperatureKelvin,
    double maximumAllowableFluxWattsPerSquareMeter,
    double* negativeSurfaceTemperatureDerivativeOut = nullptr) noexcept {
    const double temperatureDifference =
        std::max(0.0, parameters.mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    if (temperatureDifference <= 0.0 || maximumAllowableFluxWattsPerSquareMeter <= 0.0) {
        if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
            *negativeSurfaceTemperatureDerivativeOut = 0.0;
        }
        return 0.0;
    }

    const double normalizedDifference = temperatureDifference * parameters.inverseReferenceTemperatureDifferenceKelvin;
    const double solidFlux =
        parameters.solidFluxPrefactorWattsPerSquareMeter * std::pow(normalizedDifference, parameters.solidFluxExponent);
    const double magmaFlux = parameters.magmaConvectiveSlopeWattsPerSquareMeterKelvin * temperatureDifference;
    const double rawFlux = solidFlux + magmaFlux;
    if (rawFlux >= maximumAllowableFluxWattsPerSquareMeter) {
        if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
            *negativeSurfaceTemperatureDerivativeOut = 0.0;
        }
        return maximumAllowableFluxWattsPerSquareMeter;
    }

    if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
        // Exact analytical derivative for all dT > 0 (since solidFluxExponent = 1.24 > 1, d/dT is finite as dT -> 0+).
        const double solidDerivative = parameters.solidFluxExponent * parameters.solidFluxPrefactorWattsPerSquareMeter *
                                       std::pow(normalizedDifference, parameters.solidFluxExponent - 1.0) *
                                       parameters.inverseReferenceTemperatureDifferenceKelvin;
        *negativeSurfaceTemperatureDerivativeOut =
            solidDerivative + parameters.magmaConvectiveSlopeWattsPerSquareMeterKelvin;
    }
    return rawFlux;
}

// Single-owner volatile-blanketed surface outgoing longwave flux [W/m^2] and optional dF/dT_surface >= 0.
[[nodiscard]] inline double evaluateSurfaceOutgoingLongwaveFlux(
    const MantleSurfaceExchangeParameters& parameters, double surfaceTemperatureKelvin,
    double* surfaceTemperatureDerivativeOut = nullptr) noexcept {
    const double clampedTemperature = std::max(minimumPhysicalTemperatureKelvin, surfaceTemperatureKelvin);
    const double temperatureSquared = clampedTemperature * clampedTemperature;
    constexpr double spaceTemperatureSquared = minimumPhysicalTemperatureKelvin * minimumPhysicalTemperatureKelvin;
    const double netTemperatureFourth =
        std::max(0.0, temperatureSquared * temperatureSquared - spaceTemperatureSquared * spaceTemperatureSquared);
    const double outgoingFlux = parameters.radiativeCoefficientWattsPerSquareMeterKelvinFourth * netTemperatureFourth;
    if (surfaceTemperatureDerivativeOut != nullptr) {
        *surfaceTemperatureDerivativeOut = surfaceTemperatureKelvin >= minimumPhysicalTemperatureKelvin
                                               ? (4.0 * parameters.radiativeCoefficientWattsPerSquareMeterKelvinFourth *
                                                  temperatureSquared * clampedTemperature)
                                               : 0.0;
    }
    return outgoingFlux;
}

// Convenience single-point wrappers backed directly by the hoisted single-owner constitutive evaluators.
[[nodiscard]] double computeMantleGeothermalHeatFluxWattsPerSquareMeter(double mantlePotentialTemperatureKelvin,
                                                                        double surfaceTemperatureKelvin,
                                                                        double mantleMeltFraction) noexcept;

[[nodiscard]] double computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(double surfaceTemperatureKelvin,
                                                                           double mantleMeltFraction) noexcept;

// Conductive thermal lithosphere thickness diagnostic h_lith = k * (T_m - T_s) / q_geo [m].
[[nodiscard]] double computeThermalLithosphereThicknessMeters(double mantlePotentialTemperatureKelvin,
                                                              double surfaceTemperatureKelvin,
                                                              double geothermalHeatFluxWattsPerSquareMeter) noexcept;

} // namespace derivean::simulation::secularThermal
