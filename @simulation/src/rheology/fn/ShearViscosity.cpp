#include "rheology/fn/ShearViscosity.hpp"

#include "rheology/constant/RheologyConstants.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::rheology {

double computeSmoothFluidMobilityFactor(double liquidFraction, double percolationThreshold) noexcept {
    const double clampedFraction = std::clamp(liquidFraction, 0.0, 1.0);
    if (clampedFraction <= 0.0) {
        return 0.0;
    }
    if (clampedFraction >= 1.0) {
        return 1.0;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    const double inverseWidth = 1.0 / defaultRheologicalTransitionWidth;
    const double lowerBound = std::erf(-clampedThreshold * inverseWidth);
    const double upperBound = std::erf((1.0 - clampedThreshold) * inverseWidth);
    const double span = upperBound - lowerBound;
    if (!(span > 0.0)) {
        return clampedFraction;
    }
    const double evaluated = std::erf((clampedFraction - clampedThreshold) * inverseWidth);
    return std::clamp((evaluated - lowerBound) / span, 0.0, 1.0);
}

double computeSmoothFluidMobilityDerivative(double liquidFraction, double percolationThreshold) noexcept {
    if (!(liquidFraction > 0.0) || !(liquidFraction < 1.0)) {
        return 0.0;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    const double inverseWidth = 1.0 / defaultRheologicalTransitionWidth;
    const double lowerBound = std::erf(-clampedThreshold * inverseWidth);
    const double upperBound = std::erf((1.0 - clampedThreshold) * inverseWidth);
    const double span = upperBound - lowerBound;
    if (!(span > 0.0)) {
        return 1.0;
    }
    const double scaledOffset = (liquidFraction - clampedThreshold) * inverseWidth;
    return (2.0 * std::numbers::inv_sqrtpi * inverseWidth * std::exp(-(scaledOffset * scaledOffset))) / span;
}

double computeArrheniusScaledViscosityPascalSeconds(double referenceViscosityPascalSeconds, double temperatureKelvin,
                                                    double referenceTemperatureKelvin, double activationRatio,
                                                    double minimumExponent, double maximumExponent) noexcept {
    if (!std::isfinite(referenceViscosityPascalSeconds) || !(referenceViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    if (!std::isfinite(temperatureKelvin) || !std::isfinite(referenceTemperatureKelvin) ||
        !(referenceTemperatureKelvin > 0.0)) {
        return std::min(referenceViscosityPascalSeconds, maximumShearViscosityPascalSeconds);
    }
    const double safeTemperature = std::max(temperatureKelvin, minimumArrheniusTemperatureKelvin);
    const double rawExponent = activationRatio * ((referenceTemperatureKelvin / safeTemperature) - 1.0);
    const double clampedExponent = std::clamp(rawExponent, minimumExponent, maximumExponent);
    const double scaled = referenceViscosityPascalSeconds * std::exp(clampedExponent);
    if (!std::isfinite(scaled)) {
        return maximumShearViscosityPascalSeconds;
    }
    return std::min(scaled, maximumShearViscosityPascalSeconds);
}

double computePressureTemperatureCreepViscosityPascalSeconds(double referenceViscosityPascalSeconds,
                                                             double pressurePascals, double temperatureKelvin,
                                                             double activationEnergyJoulesPerMole,
                                                             double activationVolumeCubicMetersPerMole,
                                                             double referenceTemperatureKelvin,
                                                             double referencePressurePascals) noexcept {
    if (!std::isfinite(referenceViscosityPascalSeconds) || !(referenceViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    if (!std::isfinite(pressurePascals) || !std::isfinite(temperatureKelvin) ||
        !std::isfinite(activationEnergyJoulesPerMole) || !std::isfinite(activationVolumeCubicMetersPerMole) ||
        !std::isfinite(referenceTemperatureKelvin) || !(referenceTemperatureKelvin > 0.0) ||
        !std::isfinite(referencePressurePascals)) {
        return std::min(referenceViscosityPascalSeconds, maximumShearViscosityPascalSeconds);
    }
    const double safePressure = std::max(0.0, pressurePascals);
    const double safeReferencePressure = std::max(0.0, referencePressurePascals);
    const double safeTemperature = std::max(temperatureKelvin, minimumArrheniusTemperatureKelvin);
    const double enthalpyTerm = activationEnergyJoulesPerMole + safePressure * activationVolumeCubicMetersPerMole;
    const double referenceEnthalpyTerm =
        activationEnergyJoulesPerMole + safeReferencePressure * activationVolumeCubicMetersPerMole;
    const double rawExponent =
        (enthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * safeTemperature)) -
        (referenceEnthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * referenceTemperatureKelvin));
    const double clampedExponent =
        std::clamp(rawExponent, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
    const double scaled = referenceViscosityPascalSeconds * std::exp(clampedExponent);
    if (!std::isfinite(scaled)) {
        return maximumShearViscosityPascalSeconds;
    }
    return std::min(scaled, maximumShearViscosityPascalSeconds);
}

double computeSolidCreepViscosityFromEquationOfState(const thermodynamics::MaterialEquationOfState& equation,
                                                     double pressurePascals, double temperatureKelvin) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    const double solidusTemperature = thermodynamics::solidusTemperatureKelvin(equation, clampedPressure);
    if (equation.solidActivationEnergyJoulesPerMole > 0.0) {
        const double referenceTemperature = equation.solidReferenceTemperatureKelvin > 0.0
                                                ? equation.solidReferenceTemperatureKelvin
                                                : solidusTemperature;
        return computePressureTemperatureCreepViscosityPascalSeconds(
            equation.solidReferenceViscosityPascalSeconds, clampedPressure, temperatureKelvin,
            equation.solidActivationEnergyJoulesPerMole, equation.activationVolumeCubicMetersPerMole,
            referenceTemperature, equation.solidReferencePressurePascals);
    }
    return computeArrheniusScaledViscosityPascalSeconds(
        equation.solidReferenceViscosityPascalSeconds, temperatureKelvin, solidusTemperature,
        defaultSolidArrheniusActivationRatio, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
}

double computeEffectiveShearViscosityPascalSeconds(const ShearViscosityInputs& inputs) noexcept {
    if (!std::isfinite(inputs.liquidViscosityPascalSeconds) || !(inputs.liquidViscosityPascalSeconds > 0.0) ||
        !std::isfinite(inputs.solidReferenceViscosityPascalSeconds) ||
        !(inputs.solidReferenceViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }

    const double liquidReferenceTemperature =
        inputs.liquidusTemperatureKelvin > 0.0 ? inputs.liquidusTemperatureKelvin : inputs.solidusTemperatureKelvin;
    const double solidReferenceTemperature =
        inputs.solidReferenceTemperatureKelvin > 0.0
            ? inputs.solidReferenceTemperatureKelvin
            : (inputs.solidusTemperatureKelvin > 0.0 ? inputs.solidusTemperatureKelvin
                                                     : inputs.liquidusTemperatureKelvin);

    const double liquidViscosity = computeArrheniusScaledViscosityPascalSeconds(
        inputs.liquidViscosityPascalSeconds, inputs.temperatureKelvin, liquidReferenceTemperature,
        defaultLiquidArrheniusActivationRatio, minimumLiquidArrheniusExponent, maximumLiquidArrheniusExponent);
    const double rawSolidViscosity =
        inputs.solidActivationEnergyJoulesPerMole > 0.0
            ? computePressureTemperatureCreepViscosityPascalSeconds(
                  inputs.solidReferenceViscosityPascalSeconds, inputs.pressurePascals, inputs.temperatureKelvin,
                  inputs.solidActivationEnergyJoulesPerMole, inputs.activationVolumeCubicMetersPerMole,
                  solidReferenceTemperature, inputs.solidReferencePressurePascals)
            : computeArrheniusScaledViscosityPascalSeconds(
                  inputs.solidReferenceViscosityPascalSeconds, inputs.temperatureKelvin, solidReferenceTemperature,
                  defaultSolidArrheniusActivationRatio, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
    const double solidViscosity = std::max(liquidViscosity, rawSolidViscosity);

    const double fluidMobility =
        computeSmoothFluidMobilityFactor(inputs.liquidFraction, inputs.meltPercolationThreshold);
    const double logViscosity =
        (1.0 - fluidMobility) * std::log(solidViscosity) + fluidMobility * std::log(liquidViscosity);
    const double effective = std::exp(logViscosity);
    if (!std::isfinite(effective)) {
        return maximumShearViscosityPascalSeconds;
    }
    return std::clamp(effective, liquidViscosity, maximumShearViscosityPascalSeconds);
}

double computeEffectiveShearViscosityFromEquationOfState(const thermodynamics::MaterialEquationOfState& equation,
                                                         double pressurePascals, double temperatureKelvin,
                                                         double liquidFraction) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    return computeEffectiveShearViscosityPascalSeconds(ShearViscosityInputs{
        .temperatureKelvin = temperatureKelvin,
        .solidusTemperatureKelvin = thermodynamics::solidusTemperatureKelvin(equation, clampedPressure),
        .liquidusTemperatureKelvin = thermodynamics::liquidusTemperatureKelvin(equation, clampedPressure),
        .liquidFraction = liquidFraction,
        .liquidViscosityPascalSeconds = equation.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = equation.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = equation.meltPercolationThreshold,
        .pressurePascals = clampedPressure,
        .solidActivationEnergyJoulesPerMole = equation.solidActivationEnergyJoulesPerMole,
        .activationVolumeCubicMetersPerMole = equation.activationVolumeCubicMetersPerMole,
        .solidReferenceTemperatureKelvin = equation.solidReferenceTemperatureKelvin,
        .solidReferencePressurePascals = equation.solidReferencePressurePascals,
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
