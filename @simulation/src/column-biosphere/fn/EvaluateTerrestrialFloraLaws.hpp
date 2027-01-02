// Cohesive terrestrial flora, pedogenesis, wildfire, UV-shielding, and Lambert W0 equilibrium laws (~258 lines).
#pragma once

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-biosphere/fn/LambertWChebyshevTable.hpp"
#include "math/fn/Smoothstep.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnBiosphere {

// Evaluates principal branch of Lambert W_0(x) for x >= 0 to 53-bit precision via 336-byte consteval 3-panel Chebyshev
// + Corless et al. (1996) asymptotic warm-start followed by 1 exact Halley step (with safeguarded 8-step fallback).
[[nodiscard]] inline double evaluatePrincipalLambertW(double argument) noexcept {
    if (!std::isfinite(argument) || !(argument > 0.0)) {
        return 0.0;
    }
    double estimate = 0.0;
    double logArgument = 0.0;
    if (argument <= 1.0) {
        estimate = argument * thermodynamics::evaluateChebyshevPolynomial(detail::lambertUnitRatioChebyshev, argument);
    } else {
        logArgument = thermodynamics::evaluateChebyshevNaturalLogarithm(argument);
        if (logArgument <= detail::lambertMediumUpperLogArgument) {
            estimate = thermodynamics::evaluateChebyshevPolynomial(detail::lambertMediumLogChebyshev, logArgument);
        } else if (logArgument <= detail::lambertLargeUpperLogArgument) {
            estimate = thermodynamics::evaluateChebyshevPolynomial(detail::lambertLargeLogChebyshev, logArgument);
        } else {
            const double doubleLogArgument = thermodynamics::evaluateChebyshevNaturalLogarithm(logArgument);
            const double inverseLogArgument = 1.0 / logArgument;
            const double ratio = doubleLogArgument * inverseLogArgument;
            const double asymptoticCorrection =
                1.0 + (-2.0 + doubleLogArgument) * (0.5 * inverseLogArgument) +
                (6.0 - 9.0 * doubleLogArgument + 2.0 * doubleLogArgument * doubleLogArgument) *
                    ((1.0 / 6.0) * inverseLogArgument * inverseLogArgument);
            estimate = std::max(0.0, logArgument - doubleLogArgument + ratio * asymptoticCorrection);
        }
    }
    const auto applyHalleyStep = [&](double currentEstimate, double& stepOut) noexcept -> double {
        const double exponential = thermodynamics::evaluateChebyshevExponential(currentEstimate);
        const double residual = currentEstimate * exponential - argument;
        const double denominator = exponential * (currentEstimate + 1.0) -
                                   ((currentEstimate + 2.0) * residual) / (2.0 * currentEstimate + 2.0);
        if (!std::isfinite(residual) || !std::isfinite(denominator)) {
            if (!(currentEstimate > 0.0) || !(argument > 1.0) || !std::isfinite(logArgument)) {
                stepOut = 0.0;
                return currentEstimate;
            }
            // Overflow-free log-space Halley step on g(w) = w + ln(w) - ln(x) near DBL_MAX where w * exp(w) overflows.
            const double logResidual =
                currentEstimate + thermodynamics::evaluateChebyshevNaturalLogarithm(currentEstimate) - logArgument;
            const double logDerivative = 1.0 + 1.0 / currentEstimate;
            const double logDenominator =
                logDerivative + logResidual / (2.0 * currentEstimate * (currentEstimate + 1.0));
            if (!std::isfinite(logDenominator) || !(std::abs(logDenominator) > 1.0e-30)) {
                stepOut = 0.0;
                return currentEstimate;
            }
            stepOut = logResidual / logDenominator;
            return std::max(0.0, currentEstimate - stepOut);
        }
        if (!(std::abs(denominator) > 1.0e-30)) {
            stepOut = 0.0;
            return currentEstimate;
        }
        stepOut = residual / denominator;
        return std::max(0.0, currentEstimate - stepOut);
    };
    double firstStep = 0.0;
    estimate = applyHalleyStep(estimate, firstStep);
    // Halley's method has cubic convergence: |step| <= 1e-6 * estimate on step 1 guarantees < 1e-18 relative error.
    if (std::abs(firstStep) <= 1.0e-6 * estimate) [[likely]] {
        return estimate;
    }
    for (int iteration = 1; iteration < 8; ++iteration) {
        double step = 0.0;
        estimate = applyHalleyStep(estimate, step);
        if (std::abs(step) <= 1.0e-14 * std::max(estimate, 1.0)) {
            break;
        }
    }
    return estimate;
}

// Chemical & physical rock-weathering factor Phi_weather(T, P_gross, P_CO2) driving Heimsath et al. (1997) soil
// production: vanishes strictly on dry, frozen, or superheated crust.
[[nodiscard]] inline double evaluatePedogenicWeatheringFactor(double surfaceTemperatureKelvin,
                                                              double grossPrecipitationMetersPerSecond,
                                                              double carbonDioxidePartialPressurePascals,
                                                              double cryosphereFraction) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(grossPrecipitationMetersPerSecond) ||
        !(grossPrecipitationMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double thermalGate = math::evaluateSmoothStep(268.15, 278.15, surfaceTemperatureKelvin) *
                               (1.0 - math::evaluateSmoothStep(340.0, 380.0, surfaceTemperatureKelvin));
    if (!(thermalGate > 0.0)) {
        return 0.0;
    }
    const double arrhenius = std::clamp(std::exp((surfaceTemperatureKelvin - 288.15) / 25.0), 0.25, 2.5);
    const double moistureGate = math::evaluateSmoothStep(1.0e-10, 1.5e-8, grossPrecipitationMetersPerSecond);
    const double carbonDioxideFactor =
        std::clamp(std::pow(std::max(carbonDioxidePartialPressurePascals, 0.1) / 35.0, 0.25), 0.35, 2.0);
    const double unfrozenFraction = std::clamp(1.0 - cryosphereFraction, 0.0, 1.0);
    return thermalGate * arrhenius * moistureGate * carbonDioxideFactor * unfrozenFraction;
}

// Advances Heimsath et al. (1997) exponential soil pedogenesis balanced by root-stabilized background soil denudation:
//   dh/dt = P_0 * Phi_weather * (1 + gamma_bio * f_root(B)) * exp(-h / h*) - k_denude(B) * h.
// Exact initial derivative at small dt and monotonic convergence to exact Lambert-W equilibrium at large dt.
[[nodiscard]] inline double advancePedogenicSoilThicknessMeters(double currentSoilThicknessMeters,
                                                                double biomassCarbonDensityKilogramsPerSquareMeter,
                                                                double weatheringFactor,
                                                                double durationYears) noexcept {
    const double currentThickness = std::max(0.0, currentSoilThicknessMeters);
    if (!(durationYears > 0.0)) {
        return currentThickness;
    }
    const ColumnVegetationTraits traits = evaluateColumnVegetationTraits(biomassCarbonDensityKilogramsPerSquareMeter);
    const double productionRateMetersPerYear = referenceSoilProductionRateMetersPerYear *
                                               std::max(0.0, weatheringFactor) *
                                               (1.0 + bioticSoilProductionAmplification * traits.rootCohesionFraction);
    const double denudationRatePerYear =
        bareSoilDenudationRatePerYear / (1.0 + rootedSoilRetentionFactor * traits.rootCohesionFraction);

    if (!(productionRateMetersPerYear > 0.0)) {
        return currentThickness * std::exp(-std::min(denudationRatePerYear * durationYears, 80.0));
    }
    const double equilibriumThicknessMeters =
        soilProductionDecayScaleDepthMeters *
        evaluatePrincipalLambertW(productionRateMetersPerYear /
                                  (denudationRatePerYear * soilProductionDecayScaleDepthMeters));
    const double gap = equilibriumThicknessMeters - currentThickness;
    if (std::abs(gap) <= 1.0e-12) {
        return equilibriumThicknessMeters;
    }
    const double instantaneousRateMetersPerYear =
        productionRateMetersPerYear *
            std::exp(-std::min(currentThickness / soilProductionDecayScaleDepthMeters, 80.0)) -
        denudationRatePerYear * currentThickness;
    const double relaxationRatePerYear = std::max(denudationRatePerYear, instantaneousRateMetersPerYear / gap);
    const double retention = std::exp(-std::min(relaxationRatePerYear * durationYears, 80.0));
    return std::max(0.0, equilibriumThicknessMeters - gap * retention);
}

// Belcher et al. (2010) / Lenton & Watson (2000) atmospheric O2 wildfire suppression factor Phi_fire(x_O2, aridity).
[[nodiscard]] inline double evaluateWildfireSurvivalFactor(double oxygenMoleFraction, double aridityIndex) noexcept {
    if (!std::isfinite(oxygenMoleFraction) || oxygenMoleFraction <= wildfireLowerOxygenMoleFraction) {
        return 1.0;
    }
    const double ignitionRamp =
        math::evaluateSmoothStep(wildfireLowerOxygenMoleFraction, wildfireUpperOxygenMoleFraction, oxygenMoleFraction);
    const double clampedAridity = std::isfinite(aridityIndex) ? std::max(0.0, aridityIndex) : 100.0;
    const double drynessMultiplier = 0.35 + 0.65 * math::evaluateSmoothStep(0.4, 2.2, clampedAridity);
    const double mortalityFraction =
        std::clamp(wildfireMaximumMortalityFraction * ignitionRamp * drynessMultiplier, 0.0, 0.92);
    return 1.0 - mortalityFraction;
}

// Cockell (2000) stratospheric ozone UV-B/C shielding gate Phi_UV(O3) unlocking terrestrial flora post-GOE.
[[nodiscard]] inline double evaluateUltravioletOzoneShieldingFactor(double ozoneColumnDobsonUnits) noexcept {
    if (!std::isfinite(ozoneColumnDobsonUnits) ||
        !(ozoneColumnDobsonUnits > ultravioletShieldingLowerOzoneDobsonUnits)) {
        return 0.0;
    }
    return math::evaluateSmoothStep(ultravioletShieldingLowerOzoneDobsonUnits,
                                    ultravioletShieldingUpperOzoneDobsonUnits, ozoneColumnDobsonUnits);
}

// Pioneer-bootstrapped soil fertility factor Phi_soil(h) = 0.04 + 0.96 * h / (h + 0.35 m).
[[nodiscard]] inline double evaluateSoilFertilityFactor(double soilThicknessMeters) noexcept {
    const double clampedThickness = std::max(0.0, soilThicknessMeters);
    return pioneerBareRockSoilFactor +
           (1.0 - pioneerBareRockSoilFactor) * (clampedThickness / (clampedThickness + soilHalfSaturationDepthMeters));
}

// Continuous terrestrial CO2 substrate productivity factor shared by equilibrium biomass and live redox burial ODE.
[[nodiscard]] inline double evaluateTerrestrialCarbonDioxideProductivityFactor(
    double carbonDioxidePartialPressurePascals) noexcept {
    if (!std::isfinite(carbonDioxidePartialPressurePascals) || !(carbonDioxidePartialPressurePascals > 0.0)) {
        return 0.0;
    }
    return math::evaluateSmoothStep(0.5, 4.0, carbonDioxidePartialPressurePascals) *
           (carbonDioxidePartialPressurePascals /
            (carbonDioxidePartialPressurePascals + terrestrialCarbonDioxideHalfSaturationPascals));
}

// Continuous terrestrial climate factor (without CO2, UV, soil, or fire) shared by B_eq and CO2-saturated NPP capacity.
[[nodiscard]] inline double evaluateTerrestrialClimateWithoutCarbonDioxideFactor(
    double surfaceTemperatureKelvin, double grossPrecipitationMetersPerSecond, double aridityIndex,
    double cryosphereFraction) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(grossPrecipitationMetersPerSecond) ||
        !(grossPrecipitationMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double thermalFactor =
        math::evaluateSmoothStep(terrestrialFloraColdLowerTemperatureKelvin, terrestrialFloraColdUpperTemperatureKelvin,
                                 surfaceTemperatureKelvin) *
        (1.0 - math::evaluateSmoothStep(terrestrialFloraHotLowerTemperatureKelvin,
                                        terrestrialFloraHotUpperTemperatureKelvin, surfaceTemperatureKelvin));
    if (!(thermalFactor > 0.0)) {
        return 0.0;
    }
    const double clampedAridity = std::isfinite(aridityIndex) ? std::max(0.0, aridityIndex) : 100.0;
    const double rainfallFactor = math::evaluateSmoothStep(1.5e-9, 3.8e-8, grossPrecipitationMetersPerSecond);
    const double aridityFactor = 1.0 - math::evaluateSmoothStep(0.65, 3.2, clampedAridity);
    const double desertCutoff = 1.0 - math::evaluateSmoothStep(2.8, 4.5, clampedAridity);
    const double waterFactor = rainfallFactor * (0.15 + 0.85 * aridityFactor) * desertCutoff;
    const double unfrozenFraction = std::clamp(1.0 - cryosphereFraction, 0.0, 1.0);
    return thermalFactor * waterFactor * unfrozenFraction;
}

// Continuous terrestrial climate & substrate factor (without UV/soil/fire) shared by B_eq and local NPP.
[[nodiscard]] inline double evaluateTerrestrialClimateProductivityFactor(double surfaceTemperatureKelvin,
                                                                         double grossPrecipitationMetersPerSecond,
                                                                         double aridityIndex,
                                                                         double carbonDioxidePartialPressurePascals,
                                                                         double cryosphereFraction) noexcept {
    const double carbonDioxideFactor =
        evaluateTerrestrialCarbonDioxideProductivityFactor(carbonDioxidePartialPressurePascals);
    if (!(carbonDioxideFactor > 0.0)) {
        return 0.0;
    }
    return evaluateTerrestrialClimateWithoutCarbonDioxideFactor(
               surfaceTemperatureKelvin, grossPrecipitationMetersPerSecond, aridityIndex, cryosphereFraction) *
           carbonDioxideFactor;
}

// Continuous equilibrium terrestrial biomass density B_eq [kg C/m^2] in [0, 22] (Pan et al. 2011; Erb et al. 2018).
[[nodiscard]] inline double evaluateEquilibriumTerrestrialBiomassDensityKilogramsPerSquareMeter(
    double surfaceTemperatureKelvin, double surfaceLiquidFraction, double grossPrecipitationMetersPerSecond,
    double aridityIndex, double carbonDioxidePartialPressurePascals, double ozoneColumnDobsonUnits,
    double oxygenMoleFraction, double soilThicknessMeters, double cryosphereFraction, bool isSubmerged) noexcept {
    if (isSubmerged || surfaceTemperatureKelvin >= terrestrialSterilizationTemperatureKelvin ||
        surfaceLiquidFraction >= moltenCrustCutoffLiquidFraction) {
        return 0.0;
    }
    const double solidGate =
        1.0 - math::evaluateSmoothStep(0.0, moltenCrustCutoffLiquidFraction, surfaceLiquidFraction);
    const double ultravioletFactor = evaluateUltravioletOzoneShieldingFactor(ozoneColumnDobsonUnits);
    if (!(ultravioletFactor > 0.0) || !(solidGate > 0.0)) {
        return 0.0;
    }
    const double climateFactor = evaluateTerrestrialClimateProductivityFactor(
        surfaceTemperatureKelvin, grossPrecipitationMetersPerSecond, aridityIndex, carbonDioxidePartialPressurePascals,
        cryosphereFraction);
    if (!(climateFactor > 0.0)) {
        return 0.0;
    }
    const double soilFactor = evaluateSoilFertilityFactor(soilThicknessMeters);
    const double fireFactor = evaluateWildfireSurvivalFactor(oxygenMoleFraction, aridityIndex);
    return maximumTerrestrialBiomassCarbonDensityKilogramsPerSquareMeter * solidGate * ultravioletFactor *
           climateFactor * soilFactor * fireFactor;
}

} // namespace derivean::simulation::columnBiosphere
