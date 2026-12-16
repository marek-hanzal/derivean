// Cohesive temperature/pressure/melt-fraction shear viscosity law (~314 lines): Arrhenius solid creep, high-pressure
// phase-transition creep stiffening, liquid viscosity, and Costa et al. (2009) transition in linear and log space.
#include "rheology/fn/ShearViscosity.hpp"

#include "rheology/constant/RheologyConstants.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace derivean::simulation::rheology {

namespace {

// For |z| >= 6.0, erfc(6.0) = 2.15e-17 < 0.5 * ulp(1.0), so std::erf(z) == +-1.0 bit-exactly in IEEE-754 double.
[[nodiscard]] inline double exactErrorFunctionFastPath(double argument) noexcept {
    if (argument <= -6.0) {
        return -1.0;
    }
    if (argument >= 6.0) {
        return 1.0;
    }
    return std::erf(argument);
}

[[nodiscard]] std::pair<double, double> computeMobilityErrorFunctionBounds(double clampedThreshold,
                                                                           double inverseWidth) noexcept {
    return {exactErrorFunctionFastPath(-clampedThreshold * inverseWidth),
            exactErrorFunctionFastPath((1.0 - clampedThreshold) * inverseWidth)};
}

// Smooth error-function log-viscosity jump across a high-pressure crystal-structure phase transition
// (e.g. ringwoodite -> bridgmanite + ferropericlase near 23.5 GPa / 660 km; Hager 1984; Bunge et al. 1996).
[[nodiscard]] double computeHighPressureCreepLogMultiplier(double pressurePascals, double transitionPressurePascals,
                                                           double transitionWidthPascals,
                                                           double viscosityMultiplier) noexcept {
    if (!std::isfinite(pressurePascals) || !std::isfinite(transitionPressurePascals) ||
        !(transitionPressurePascals > 0.0) || !std::isfinite(viscosityMultiplier) || !(viscosityMultiplier > 1.0)) {
        return 0.0;
    }
    const double safePressure = std::max(0.0, pressurePascals);
    const double safeWidth = (std::isfinite(transitionWidthPascals) && transitionWidthPascals > 0.0)
                                 ? transitionWidthPascals
                                 : (0.08 * transitionPressurePascals);
    const double transitionPhase =
        0.5 * (1.0 + exactErrorFunctionFastPath((safePressure - transitionPressurePascals) / safeWidth));
    if (!(transitionPhase > 0.0)) {
        return 0.0;
    }
    return transitionPhase * std::log(viscosityMultiplier);
}

} // namespace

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
    const auto [lowerBound, upperBound] = computeMobilityErrorFunctionBounds(clampedThreshold, inverseWidth);
    const double span = upperBound - lowerBound;
    if (!(span > 0.0)) {
        return clampedFraction;
    }
    const double evaluated = exactErrorFunctionFastPath((clampedFraction - clampedThreshold) * inverseWidth);
    return std::clamp((evaluated - lowerBound) / span, 0.0, 1.0);
}

double computeSmoothFluidMobilityDerivative(double liquidFraction, double percolationThreshold) noexcept {
    if (!(liquidFraction > 0.0) || !(liquidFraction < 1.0)) {
        return 0.0;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    const double inverseWidth = 1.0 / defaultRheologicalTransitionWidth;
    const auto [lowerBound, upperBound] = computeMobilityErrorFunctionBounds(clampedThreshold, inverseWidth);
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
    double baseViscosity = 0.0;
    if (equation.solidActivationEnergyJoulesPerMole > 0.0) {
        const double referenceTemperature = equation.solidReferenceTemperatureKelvin > 0.0
                                                ? equation.solidReferenceTemperatureKelvin
                                                : solidusTemperature;
        baseViscosity = computePressureTemperatureCreepViscosityPascalSeconds(
            equation.solidReferenceViscosityPascalSeconds, clampedPressure, temperatureKelvin,
            equation.solidActivationEnergyJoulesPerMole, equation.activationVolumeCubicMetersPerMole,
            referenceTemperature, equation.solidReferencePressurePascals);
    } else {
        baseViscosity = computeArrheniusScaledViscosityPascalSeconds(
            equation.solidReferenceViscosityPascalSeconds, temperatureKelvin, solidusTemperature,
            defaultSolidArrheniusActivationRatio, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
    }
    if (!(baseViscosity > 0.0)) {
        return 0.0;
    }
    const double logJump = computeHighPressureCreepLogMultiplier(
        clampedPressure, equation.highPressureCreepTransitionPressurePascals,
        equation.highPressureCreepTransitionWidthPascals, equation.highPressureCreepViscosityMultiplier);
    if (!(logJump > 0.0)) {
        return baseViscosity;
    }
    const double stiffened = baseViscosity * std::exp(logJump);
    return std::isfinite(stiffened) ? std::min(stiffened, maximumShearViscosityPascalSeconds)
                                    : maximumShearViscosityPascalSeconds;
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

    const double logPhaseStiffening = computeHighPressureCreepLogMultiplier(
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
