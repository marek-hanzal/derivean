#include "rheology/fn/ShearViscosity.hpp"

#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "rheology/fn/ShearViscosityInternal.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::rheology {

double computeSmoothFluidMobilityFactor(double liquidFraction, double percolationThreshold) noexcept {
    return evaluateNormalizedMeltMobilityFactor(liquidFraction, percolationThreshold,
                                                defaultRheologicalTransitionWidth);
}

double computeSmoothFluidMobilityDerivative(double liquidFraction, double percolationThreshold) noexcept {
    return evaluateNormalizedMeltMobilityDerivative(liquidFraction, percolationThreshold,
                                                    defaultRheologicalTransitionWidth);
}

double computeLogEffectiveShearViscosityWithCachedLogs(const ShearViscosityInputs& inputs,
                                                       double logLiquidReferenceViscosity,
                                                       double logSolidReferenceViscosity) noexcept {
    if (!std::isfinite(inputs.liquidViscosityPascalSeconds) || !(inputs.liquidViscosityPascalSeconds > 0.0) ||
        !std::isfinite(inputs.solidReferenceViscosityPascalSeconds) ||
        !(inputs.solidReferenceViscosityPascalSeconds > 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    static const double logMaximumViscosity = std::log(maximumShearViscosityPascalSeconds);

    const double liquidReferenceTemperature =
        inputs.liquidusTemperatureKelvin > 0.0 ? inputs.liquidusTemperatureKelvin : inputs.solidusTemperatureKelvin;
    double logLiquidViscosity = std::min(logLiquidReferenceViscosity, logMaximumViscosity);
    if (std::isfinite(inputs.temperatureKelvin) && std::isfinite(liquidReferenceTemperature) &&
        liquidReferenceTemperature > 0.0) {
        const double safeTemperature = std::max(inputs.temperatureKelvin, minimumArrheniusTemperatureKelvin);
        const double rawExponent =
            defaultLiquidArrheniusActivationRatio * ((liquidReferenceTemperature / safeTemperature) - 1.0);
        const double clampedExponent =
            std::clamp(rawExponent, minimumLiquidArrheniusExponent, maximumLiquidArrheniusExponent);
        logLiquidViscosity = std::min(logLiquidReferenceViscosity + clampedExponent, logMaximumViscosity);
    }

    const double fluidMobility =
        computeSmoothFluidMobilityFactor(inputs.liquidFraction, inputs.meltPercolationThreshold);
    if (fluidMobility >= 1.0) {
        return logLiquidViscosity;
    }

    const double solidReferenceTemperature =
        inputs.solidReferenceTemperatureKelvin > 0.0
            ? inputs.solidReferenceTemperatureKelvin
            : (inputs.solidusTemperatureKelvin > 0.0 ? inputs.solidusTemperatureKelvin
                                                     : inputs.liquidusTemperatureKelvin);
    double logRawSolidViscosity = std::min(logSolidReferenceViscosity, logMaximumViscosity);
    if (inputs.solidActivationEnergyJoulesPerMole > 0.0) {
        if (std::isfinite(inputs.pressurePascals) && std::isfinite(inputs.temperatureKelvin) &&
            std::isfinite(inputs.solidActivationEnergyJoulesPerMole) &&
            std::isfinite(inputs.activationVolumeCubicMetersPerMole) && std::isfinite(solidReferenceTemperature) &&
            solidReferenceTemperature > 0.0 && std::isfinite(inputs.solidReferencePressurePascals)) {
            const double safePressure = std::max(0.0, inputs.pressurePascals);
            const double safeReferencePressure = std::max(0.0, inputs.solidReferencePressurePascals);
            const double safeTemperature = std::max(inputs.temperatureKelvin, minimumArrheniusTemperatureKelvin);
            const double enthalpyTerm =
                inputs.solidActivationEnergyJoulesPerMole + safePressure * inputs.activationVolumeCubicMetersPerMole;
            const double referenceEnthalpyTerm = inputs.solidActivationEnergyJoulesPerMole +
                                                 safeReferencePressure * inputs.activationVolumeCubicMetersPerMole;
            const double rawExponent =
                (enthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * safeTemperature)) -
                (referenceEnthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * solidReferenceTemperature));
            const double clampedExponent =
                std::clamp(rawExponent, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
            logRawSolidViscosity = std::min(logSolidReferenceViscosity + clampedExponent, logMaximumViscosity);
        }
    } else if (std::isfinite(inputs.temperatureKelvin) && std::isfinite(solidReferenceTemperature) &&
               solidReferenceTemperature > 0.0) {
        const double safeTemperature = std::max(inputs.temperatureKelvin, minimumArrheniusTemperatureKelvin);
        const double rawExponent =
            defaultSolidArrheniusActivationRatio * ((solidReferenceTemperature / safeTemperature) - 1.0);
        const double clampedExponent =
            std::clamp(rawExponent, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
        logRawSolidViscosity = std::min(logSolidReferenceViscosity + clampedExponent, logMaximumViscosity);
    }

    const double logPhaseStiffening = detail::computeHighPressureCreepLogMultiplier(
        inputs.pressurePascals, inputs.highPressureCreepTransitionPressurePascals,
        inputs.highPressureCreepTransitionWidthPascals, inputs.highPressureCreepViscosityMultiplier);
    const double logSolidViscosity =
        std::min(std::max(logLiquidViscosity, logRawSolidViscosity + logPhaseStiffening), logMaximumViscosity);
    if (fluidMobility <= 0.0) {
        return logSolidViscosity;
    }
    const double logEffective = (1.0 - fluidMobility) * logSolidViscosity + fluidMobility * logLiquidViscosity;
    return std::clamp(logEffective, logLiquidViscosity, logMaximumViscosity);
}

double computeEffectiveShearViscosityPascalSeconds(const ShearViscosityInputs& inputs) noexcept {
    if (!std::isfinite(inputs.liquidViscosityPascalSeconds) || !(inputs.liquidViscosityPascalSeconds > 0.0) ||
        !std::isfinite(inputs.solidReferenceViscosityPascalSeconds) ||
        !(inputs.solidReferenceViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    const double logEffective = computeLogEffectiveShearViscosityWithCachedLogs(
        inputs, std::log(inputs.liquidViscosityPascalSeconds), std::log(inputs.solidReferenceViscosityPascalSeconds));
    if (!std::isfinite(logEffective)) {
        return 0.0;
    }
    const double effective = std::exp(logEffective);
    return std::isfinite(effective) ? std::min(effective, maximumShearViscosityPascalSeconds)
                                    : maximumShearViscosityPascalSeconds;
}

double computeEffectiveShearViscosityFromEquationOfState(const thermodynamics::MaterialEquationOfState& equation,
                                                         double pressurePascals, double temperatureKelvin,
                                                         double liquidFraction) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    const auto [solidusTemperature, liquidusTemperature] =
        thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedPressure);
    return computeEffectiveShearViscosityPascalSeconds(ShearViscosityInputs{
        .temperatureKelvin = temperatureKelvin,
        .solidusTemperatureKelvin = solidusTemperature,
        .liquidusTemperatureKelvin = liquidusTemperature,
        .liquidFraction = liquidFraction,
        .liquidViscosityPascalSeconds = equation.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = equation.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = equation.meltPercolationThreshold,
        .pressurePascals = clampedPressure,
        .solidActivationEnergyJoulesPerMole = equation.solidActivationEnergyJoulesPerMole,
        .activationVolumeCubicMetersPerMole = equation.activationVolumeCubicMetersPerMole,
        .solidReferenceTemperatureKelvin = equation.solidReferenceTemperatureKelvin,
        .solidReferencePressurePascals = equation.solidReferencePressurePascals,
        .highPressureCreepTransitionPressurePascals = equation.highPressureCreepTransitionPressurePascals,
        .highPressureCreepTransitionWidthPascals = equation.highPressureCreepTransitionWidthPascals,
        .highPressureCreepViscosityMultiplier = equation.highPressureCreepViscosityMultiplier,
    });
}

double computeViscousShearHeatingPowerWatts(double dynamicViscosityPascalSeconds,
                                            double unitDischargeSquareMetersPerSecond, double mobileDepthMeters,
                                            double edgeLengthMeters, double centerDistanceMeters,
                                            double minimumDepthMeters) noexcept {
    if (!std::isfinite(dynamicViscosityPascalSeconds) || !(dynamicViscosityPascalSeconds > 0.0) ||
        !std::isfinite(unitDischargeSquareMetersPerSecond) || unitDischargeSquareMetersPerSecond == 0.0 ||
        !std::isfinite(mobileDepthMeters) || !(mobileDepthMeters > 0.0) || !std::isfinite(edgeLengthMeters) ||
        !(edgeLengthMeters > 0.0) || !std::isfinite(centerDistanceMeters) || !(centerDistanceMeters > 0.0)) {
        return 0.0;
    }
    const double safeMinimumDepth =
        (std::isfinite(minimumDepthMeters) && minimumDepthMeters > 0.0) ? minimumDepthMeters : 1.0e-3;
    const double effectiveDepth = std::max(mobileDepthMeters, safeMinimumDepth);
    const double depthCubed = effectiveDepth * effectiveDepth * effectiveDepth;
    const double powerWatts = (3.0 * dynamicViscosityPascalSeconds / depthCubed) *
                              (unitDischargeSquareMetersPerSecond * unitDischargeSquareMetersPerSecond) *
                              edgeLengthMeters * centerDistanceMeters;
    return (std::isfinite(powerWatts) && powerWatts > 0.0) ? powerWatts : 0.0;
}

} // namespace derivean::simulation::rheology
