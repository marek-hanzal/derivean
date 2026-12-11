#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

struct MantleCrustPairTrialSolution {
    double crustTemperatureKelvin = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double crustMinusSurfaceKelvin = 0.0;
    double derivativeWithRespectToSurface = 0.0;
};

// Solve H(T_m, m_u) + a_mc * (T_m - T_c) = targetMantleEnthalpy on the exact nonlinear enthalpy curve.
[[nodiscard]] inline double solveExactMantleTemperatureForCrustTrial(
    double crustTemperatureKelvin, double targetMantleEnthalpyJoulesPerSquareMeter,
    double upperMantleColumnMassKilogramsPerSquareMeter, double upperMantleSensibleCapacity,
    double scaledMantleToCrustConductance, double initialTemperatureHintKelvin,
    double& derivativeWithRespectToCrustOut) noexcept {
    const double linearCandidate =
        (targetMantleEnthalpyJoulesPerSquareMeter + scaledMantleToCrustConductance * crustTemperatureKelvin) /
        (upperMantleSensibleCapacity + scaledMantleToCrustConductance);
    if (linearCandidate <= mantleEffectiveSolidusTemperatureKelvin) {
        derivativeWithRespectToCrustOut =
            scaledMantleToCrustConductance / (upperMantleSensibleCapacity + scaledMantleToCrustConductance);
        return std::max(minimumPhysicalTemperatureKelvin, linearCandidate);
    }

    const auto evaluateResidual = [&](double candidateTemperature) noexcept {
        return computeMantleColumnEnthalpyJoulesPerSquareMeter(candidateTemperature,
                                                               upperMantleColumnMassKilogramsPerSquareMeter) +
               scaledMantleToCrustConductance * (candidateTemperature - crustTemperatureKelvin) -
               targetMantleEnthalpyJoulesPerSquareMeter;
    };

    double lowTemperature = mantleEffectiveSolidusTemperatureKelvin;
    double highTemperature = std::max({linearCandidate, crustTemperatureKelvin, initialTemperatureHintKelvin,
                                       mantleEffectiveSolidusTemperatureKelvin + 1.0}) +
                             1.0;
    for (int expansion = 0; expansion < 24 && evaluateResidual(highTemperature) < 0.0; ++expansion) {
        lowTemperature = highTemperature;
        highTemperature = lowTemperature + std::max(highTemperature, 100.0);
    }

    double temperature = std::clamp(initialTemperatureHintKelvin, lowTemperature, highTemperature);
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double residual = evaluateResidual(temperature);
        if (residual < 0.0) {
            lowTemperature = temperature;
        } else {
            highTemperature = temperature;
        }
        const double scale = std::max({1.0, std::abs(targetMantleEnthalpyJoulesPerSquareMeter),
                                       scaledMantleToCrustConductance * std::max(temperature, crustTemperatureKelvin)});
        if ((highTemperature - lowTemperature) <= 1.0e-12 * std::max(1.0, temperature) ||
            std::abs(residual) <= 1.0e-13 * scale) {
            break;
        }
        const double slope = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                 temperature, upperMantleColumnMassKilogramsPerSquareMeter) +
                             scaledMantleToCrustConductance;
        const double newtonStep =
            slope > 0.0 ? (temperature - residual / slope) : 0.5 * (lowTemperature + highTemperature);
        temperature = (newtonStep > lowTemperature && newtonStep < highTemperature)
                          ? newtonStep
                          : 0.5 * (lowTemperature + highTemperature);
    }

    const double finalSlope = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                  temperature, upperMantleColumnMassKilogramsPerSquareMeter) +
                              scaledMantleToCrustConductance;
    derivativeWithRespectToCrustOut = finalSlope > 0.0 ? (scaledMantleToCrustConductance / finalSlope) : 0.0;
    return temperature;
}

// Solve H(T_c, m_c) + a_mc * (T_c - T_m(T_c)) + a_cs * (T_c - T_s) = targetCrustEnthalpy on the exact nonlinear
// enthalpy curves of both upper mantle and crust; reduces to an exact 1-step closed form when both layers are solid.
[[nodiscard]] inline MantleCrustPairTrialSolution solveExactCrustAndMantleForSurfaceTrial(
    double surfaceTemperatureKelvin, double targetMantleEnthalpyJoulesPerSquareMeter,
    double targetCrustEnthalpyJoulesPerSquareMeter, double upperMantleColumnMassKilogramsPerSquareMeter,
    double crustColumnMassKilogramsPerSquareMeter, double scaledMantleToCrustConductance,
    double scaledHalfCrustConductance, double mantleTemperatureHintKelvin, double crustTemperatureHintKelvin) noexcept {
    const double upperSensibleCapacity =
        upperMantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double crustSensibleCapacity =
        crustColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;

    // Exact cancellation-free solid-solid closed form (covers >99% of post-Hadean timesteps with zero inner Newton).
    const double coupledMantleWeight = (scaledMantleToCrustConductance * upperSensibleCapacity) /
                                       (upperSensibleCapacity + scaledMantleToCrustConductance);
    const double solidDenominator = crustSensibleCapacity + coupledMantleWeight + scaledHalfCrustConductance;
    const double preheatedMantleSolidTemperature = targetMantleEnthalpyJoulesPerSquareMeter / upperSensibleCapacity;
    const double preheatedCrustSolidTemperature = targetCrustEnthalpyJoulesPerSquareMeter / crustSensibleCapacity;
    const double solidCrustMinusSurface =
        (crustSensibleCapacity * (preheatedCrustSolidTemperature - surfaceTemperatureKelvin) +
         coupledMantleWeight * (preheatedMantleSolidTemperature - surfaceTemperatureKelvin)) /
        solidDenominator;
    const double solidCrustTemperature = surfaceTemperatureKelvin + solidCrustMinusSurface;
    const double solidMantleTemperature =
        (targetMantleEnthalpyJoulesPerSquareMeter + scaledMantleToCrustConductance * solidCrustTemperature) /
        (upperSensibleCapacity + scaledMantleToCrustConductance);
    if (solidCrustTemperature <= mantleEffectiveSolidusTemperatureKelvin &&
        solidMantleTemperature <= mantleEffectiveSolidusTemperatureKelvin &&
        solidCrustTemperature >= minimumPhysicalTemperatureKelvin &&
        solidMantleTemperature >= minimumPhysicalTemperatureKelvin) {
        return MantleCrustPairTrialSolution{
            .crustTemperatureKelvin = solidCrustTemperature,
            .mantleTemperatureKelvin = solidMantleTemperature,
            .crustMinusSurfaceKelvin = solidCrustMinusSurface,
            .derivativeWithRespectToSurface = scaledHalfCrustConductance / solidDenominator,
        };
    }

    // Exact solid-crust / mush-or-molten-mantle 1D reduction: when crust stays below solidus while mantle crosses
    // solidus/liquidus (common across Hadean/Archean steps), eliminate linear T_c(T_m) into one exact 1D mantle solve.
    const double crustToSurfaceCapacity = crustSensibleCapacity + scaledHalfCrustConductance;
    const double crustDenominator = crustToSurfaceCapacity + scaledMantleToCrustConductance;
    const double effectiveMantleConductance =
        (scaledMantleToCrustConductance * crustToSurfaceCapacity) / crustDenominator;
    const double effectiveCrustSinkTemperature =
        (targetCrustEnthalpyJoulesPerSquareMeter + scaledHalfCrustConductance * surfaceTemperatureKelvin) /
        crustToSurfaceCapacity;
    double unusedEffectiveDerivative = 0.0;
    const double reducedMantleTemperature = solveExactMantleTemperatureForCrustTrial(
        effectiveCrustSinkTemperature, targetMantleEnthalpyJoulesPerSquareMeter,
        upperMantleColumnMassKilogramsPerSquareMeter, upperSensibleCapacity, effectiveMantleConductance,
        mantleTemperatureHintKelvin, unusedEffectiveDerivative);
    const double reducedCrustMinusSurface =
        (crustSensibleCapacity * (preheatedCrustSolidTemperature - surfaceTemperatureKelvin) +
         scaledMantleToCrustConductance * (reducedMantleTemperature - surfaceTemperatureKelvin)) /
        crustDenominator;
    const double reducedCrustTemperature = surfaceTemperatureKelvin + reducedCrustMinusSurface;
    if (reducedCrustTemperature <= mantleEffectiveSolidusTemperatureKelvin &&
        reducedCrustTemperature >= minimumPhysicalTemperatureKelvin) {
        const double mantleSlope = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                       reducedMantleTemperature, upperMantleColumnMassKilogramsPerSquareMeter) +
                                   scaledMantleToCrustConductance;
        const double mantleDerivativeWithRespectToCrust =
            mantleSlope > 0.0 ? (scaledMantleToCrustConductance / mantleSlope) : 0.0;
        const double effectiveCrustSlope =
            crustToSurfaceCapacity + scaledMantleToCrustConductance * (1.0 - mantleDerivativeWithRespectToCrust);
        return MantleCrustPairTrialSolution{
            .crustTemperatureKelvin = reducedCrustTemperature,
            .mantleTemperatureKelvin = reducedMantleTemperature,
            .crustMinusSurfaceKelvin = reducedCrustMinusSurface,
            .derivativeWithRespectToSurface =
                effectiveCrustSlope > 0.0 ? (scaledHalfCrustConductance / effectiveCrustSlope) : 0.0,
        };
    }

    // Solve directly in crustMinusSurface = T_c - T_s to avoid catastrophic cancellation on thin high-conductance
    // mushy/molten crust columns where T_c and T_s agree to many digits while a_cs * (T_c - T_s) carries full flux.
    const auto evaluateCrustSystem = [&](double candidateDeltaKelvin, double& mantleTemperatureOut, double& residualOut,
                                         double& slopeOut) noexcept {
        const double candidateCrustTemperature = surfaceTemperatureKelvin + candidateDeltaKelvin;
        double mantleDerivative = 0.0;
        mantleTemperatureOut = solveExactMantleTemperatureForCrustTrial(
            candidateCrustTemperature, targetMantleEnthalpyJoulesPerSquareMeter,
            upperMantleColumnMassKilogramsPerSquareMeter, upperSensibleCapacity, scaledMantleToCrustConductance,
            mantleTemperatureHintKelvin, mantleDerivative);
        residualOut = computeMantleColumnEnthalpyJoulesPerSquareMeter(candidateCrustTemperature,
                                                                      crustColumnMassKilogramsPerSquareMeter) +
                      scaledMantleToCrustConductance * (candidateCrustTemperature - mantleTemperatureOut) +
                      scaledHalfCrustConductance * candidateDeltaKelvin - targetCrustEnthalpyJoulesPerSquareMeter;
        slopeOut = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                       candidateCrustTemperature, crustColumnMassKilogramsPerSquareMeter) +
                   scaledMantleToCrustConductance * (1.0 - mantleDerivative) + scaledHalfCrustConductance;
    };

    double lowDelta = minimumPhysicalTemperatureKelvin - surfaceTemperatureKelvin;
    double highDelta = std::max({0.0, mantleTemperatureHintKelvin - surfaceTemperatureKelvin,
                                 crustTemperatureHintKelvin - surfaceTemperatureKelvin, solidCrustMinusSurface}) +
                       1.0;
    double mantleTemperature = mantleTemperatureHintKelvin;
    double highResidual = 0.0;
    double highSlope = 0.0;
    evaluateCrustSystem(highDelta, mantleTemperature, highResidual, highSlope);
    for (int expansion = 0; expansion < 24 && highResidual < 0.0; ++expansion) {
        lowDelta = highDelta;
        highDelta = lowDelta + std::max(std::abs(highDelta), 100.0);
        evaluateCrustSystem(highDelta, mantleTemperature, highResidual, highSlope);
    }

    double crustMinusSurface = std::clamp(crustTemperatureHintKelvin - surfaceTemperatureKelvin, lowDelta, highDelta);
    double finalSlope = solidDenominator;
    bool evaluatedAtCurrentDelta = false;
    for (int iteration = 0; iteration < 64; ++iteration) {
        double residual = 0.0;
        evaluateCrustSystem(crustMinusSurface, mantleTemperature, residual, finalSlope);
        evaluatedAtCurrentDelta = true;
        if (residual < 0.0) {
            lowDelta = crustMinusSurface;
        } else {
            highDelta = crustMinusSurface;
        }
        const double candidateCrustTemperature = surfaceTemperatureKelvin + crustMinusSurface;
        const double scale =
            std::max({1.0, std::abs(targetCrustEnthalpyJoulesPerSquareMeter),
                      scaledMantleToCrustConductance * std::abs(candidateCrustTemperature - mantleTemperature)});
        if ((highDelta - lowDelta) <= 1.0e-14 * std::max(std::abs(crustMinusSurface), 1.0e-15) ||
            std::abs(residual) <= 1.0e-13 * scale) {
            break;
        }
        const double newtonStep =
            finalSlope > 0.0 ? (crustMinusSurface - residual / finalSlope) : 0.5 * (lowDelta + highDelta);
        crustMinusSurface =
            (newtonStep > lowDelta && newtonStep < highDelta) ? newtonStep : 0.5 * (lowDelta + highDelta);
        evaluatedAtCurrentDelta = false;
    }

    if (!evaluatedAtCurrentDelta) {
        double finalResidual = 0.0;
        evaluateCrustSystem(crustMinusSurface, mantleTemperature, finalResidual, finalSlope);
    }
    return MantleCrustPairTrialSolution{
        .crustTemperatureKelvin = surfaceTemperatureKelvin + crustMinusSurface,
        .mantleTemperatureKelvin = mantleTemperature,
        .crustMinusSurfaceKelvin = crustMinusSurface,
        .derivativeWithRespectToSurface = finalSlope > 0.0 ? (scaledHalfCrustConductance / finalSlope) : 0.0,
    };
}

} // namespace derivean::simulation::secularThermal
