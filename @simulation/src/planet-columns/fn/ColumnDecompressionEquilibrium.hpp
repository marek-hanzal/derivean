#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::simulation::planetColumns {
namespace detail {

[[nodiscard]] inline std::pair<double, double> evaluateLithostaticPressureAndGradient(double depthMeters,
                                                                                      double clampedFelsicMeters,
                                                                                      double clampedBasaltMeters,
                                                                                      double gravity) noexcept {
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    if (!(depthMeters > 0.0)) {
        return {0.0, felsicDensity * gravity};
    }
    const double totalCrustMeters = clampedFelsicMeters + clampedBasaltMeters;
    if (depthMeters >= totalCrustMeters) {
        const double columnMass = clampedFelsicMeters * felsicDensity + clampedBasaltMeters * basaltDensity +
                                  (depthMeters - totalCrustMeters) * mantleDensity;
        return {columnMass * gravity, mantleDensity * gravity};
    }
    if (depthMeters >= clampedFelsicMeters) {
        const double columnMass =
            clampedFelsicMeters * felsicDensity + (depthMeters - clampedFelsicMeters) * basaltDensity;
        return {columnMass * gravity, basaltDensity * gravity};
    }
    return {depthMeters * felsicDensity * gravity, felsicDensity * gravity};
}

[[nodiscard]] inline double invertLithostaticPressureToDepthMeters(double pressurePascals, double clampedFelsicMeters,
                                                                   double clampedBasaltMeters,
                                                                   double gravity) noexcept {
    if (!(pressurePascals > 0.0) || !(gravity > 0.0)) {
        return 0.0;
    }
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBasePressure = clampedFelsicMeters * felsicDensity * gravity;
    if (pressurePascals <= felsicBasePressure) {
        return pressurePascals / (felsicDensity * gravity);
    }
    const double crustBasePressure = felsicBasePressure + clampedBasaltMeters * basaltDensity * gravity;
    if (pressurePascals <= crustBasePressure) {
        return clampedFelsicMeters + (pressurePascals - felsicBasePressure) / (basaltDensity * gravity);
    }
    return (clampedFelsicMeters + clampedBasaltMeters) +
           (pressurePascals - crustBasePressure) / (mantleDensity * gravity);
}

// Solves e * log1p(P(z) / P_0) - a * z = log(T_p / T_s0) on [lidDepth, maxDepth] using exact analytical log-space
// safeguarded Newton-Raphson seeded from the closed-form a = 0 solution (converges to < 1e-12 in 2-3 log1p steps).
[[nodiscard]] inline double solveLogSpaceSolidusCrossingDepthMeters(double logTemperatureRatio, double lidDepthMeters,
                                                                    double maximumDepthMeters, double lidLogCurve,
                                                                    double maximumDepthLogCurve,
                                                                    double clampedFelsicMeters,
                                                                    double clampedBasaltMeters, double gravity,
                                                                    double adiabatExponentPerMeter) noexcept {
    if (!(lidLogCurve < logTemperatureRatio)) {
        return lidDepthMeters;
    }
    if (!(maximumDepthLogCurve > logTemperatureRatio)) {
        return maximumDepthMeters;
    }
    const auto& solidus = thermodynamics::forsteriteEquationOfState.solidus;
    const double pressureScale = solidus.pressureScalePascals;
    const double inversePressureScale = 1.0 / pressureScale;
    const double exponent = solidus.exponent;

    double lowDepth = lidDepthMeters;
    double highDepth = maximumDepthMeters;
    const double initialPressurePascals = pressureScale * std::expm1(logTemperatureRatio / exponent);
    double candidate = invertLithostaticPressureToDepthMeters(initialPressurePascals, clampedFelsicMeters,
                                                              clampedBasaltMeters, gravity);
    const double initialMargin = 1.0e-4 * (highDepth - lowDepth);
    if (!(candidate > lowDepth + initialMargin && candidate < highDepth - initialMargin)) {
        candidate = 0.5 * (lowDepth + highDepth);
    }

    for (int iteration = 0; iteration < 10 && (highDepth - lowDepth) > 1.0e-3; ++iteration) {
        const auto [pressurePascals, pressureGradient] =
            evaluateLithostaticPressureAndGradient(candidate, clampedFelsicMeters, clampedBasaltMeters, gravity);
        const double residual = exponent * std::log1p(pressurePascals * inversePressureScale) -
                                adiabatExponentPerMeter * candidate - logTemperatureRatio;
        if (std::abs(residual) <= 1.0e-12) {
            return candidate;
        }
        if (residual < 0.0) {
            lowDepth = candidate;
        } else {
            highDepth = candidate;
        }
        const double slope =
            (exponent * pressureGradient) / (pressureScale + pressurePascals) - adiabatExponentPerMeter;
        double nextCandidate = 0.5 * (lowDepth + highDepth);
        if (slope > 1.0e-18) {
            const double newtonDepth = candidate - residual / slope;
            if (newtonDepth > lowDepth && newtonDepth < highDepth) {
                nextCandidate = newtonDepth;
            }
        }
        candidate = nextCandidate;
    }
    return 0.5 * (lowDepth + highDepth);
}

[[nodiscard]] inline double evaluateDecompressionNodeMeltFraction(
    double potentialTemperatureKelvin, double adiabatFactor, double solidusKelvin, double effectiveTemperatureSpan,
    bool includePostClinopyroxeneMelting = false) noexcept {
    // Clinopyroxene-out peridotite basaltic melt fertility bound F_cpx = 0.22 (Katz, Spiegelman & Langmuir 2003,
    // G-Cubed 4(9):1073, Sec. 2.2 Eq. 8-10): passive MORB caps at F_cpx, while hot Archean picritic/komatiitic plumes
    // continue melting orthopyroxene + olivine above F_cpx at ~0.5x productivity up to F_max = 0.40 (Herzberg, Condie
    // & Korenaga 2010, EPSL 292:79-88).
    const double rawMeltFraction =
        std::max(0.0, potentialTemperatureKelvin * adiabatFactor - solidusKelvin) / effectiveTemperatureSpan;
    if (!includePostClinopyroxeneMelting || rawMeltFraction <= maximumMantleBasaltMeltFertilityFraction) {
        return std::clamp(rawMeltFraction, 0.0, maximumMantleBasaltMeltFertilityFraction);
    }
    constexpr double postClinopyroxeneProductivityRatio = 0.50;
    constexpr double maximumPlumePeridotiteMeltFraction = 0.40;
    return std::min(maximumPlumePeridotiteMeltFraction,
                    maximumMantleBasaltMeltFertilityFraction +
                        postClinopyroxeneProductivityRatio *
                            (rawMeltFraction - maximumMantleBasaltMeltFertilityFraction));
}

[[nodiscard]] inline std::array<double, 2U> integrateDecompressionColumnPairMeters(
    double primaryTemperatureKelvin, double secondaryTemperatureKelvin, double topDepthMeters, double bottomDepthMeters,
    double clampedBasaltMeters, double clampedFelsicMeters, double surfaceGravityMetersPerSecondSquared,
    double adiabatExponentPerMeter, bool includePostClinopyroxeneMelting = false) noexcept {
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const double latentShiftKelvin =
        mantleEquation.latentHeatOfFusionJoulesPerKilogram / mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    constexpr double gaussOffset = 0.77459666924148337704; // sqrt(3 / 5)
    constexpr std::array<double, 3U> gaussNodes{-gaussOffset, 0.0, gaussOffset};
    constexpr std::array<double, 3U> gaussWeights{5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    constexpr double densityRatio =
        referenceMantleDensityKilogramsPerCubicMeter / referenceBasaltDensityKilogramsPerCubicMeter;
    const double midpoint = 0.5 * (topDepthMeters + bottomDepthMeters);
    const double halfSpan = 0.5 * (bottomDepthMeters - topDepthMeters);
    double primaryIntegral = 0.0;
    double secondaryIntegral = 0.0;
    for (std::size_t nodeIndex = 0U; nodeIndex < 3U; ++nodeIndex) {
        const double depthMeters = midpoint + halfSpan * gaussNodes[nodeIndex];
        const double pressurePascals =
            evaluateLithostaticPressureAndGradient(depthMeters, clampedFelsicMeters, clampedBasaltMeters,
                                                   surfaceGravityMetersPerSecondSquared)
                .first;
        const auto [solidusKelvin, liquidusKelvin] =
            thermodynamics::solidusAndLiquidusTemperaturesKelvin(mantleEquation, pressurePascals);
        const double adiabatFactor = std::exp(adiabatExponentPerMeter * depthMeters);
        const double effectiveSpan = std::max(1.0, (liquidusKelvin - solidusKelvin) + latentShiftKelvin);
        const double weight = gaussWeights[nodeIndex];
        primaryIntegral +=
            weight * evaluateDecompressionNodeMeltFraction(primaryTemperatureKelvin, adiabatFactor, solidusKelvin,
                                                           effectiveSpan, includePostClinopyroxeneMelting);
        if (secondaryTemperatureKelvin > 0.0) {
            secondaryIntegral +=
                weight * evaluateDecompressionNodeMeltFraction(secondaryTemperatureKelvin, adiabatFactor, solidusKelvin,
                                                               effectiveSpan, includePostClinopyroxeneMelting);
        }
    }
    const double scale = densityRatio * halfSpan;
    return {scale * primaryIntegral, scale * secondaryIntegral};
}

} // namespace detail

// Piece-wise continuous lithostatic overburden pressure [Pa] at depth z through felsic crust, mafic crust, and
// upper mantle (strictly proportional to local planetary gravity).
[[nodiscard]] inline double computeLithostaticPressurePascals(double depthMeters, double basaltThicknessMeters,
                                                              double felsicThicknessMeters,
                                                              double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(depthMeters > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    return detail::evaluateLithostaticPressureAndGradient(depthMeters, std::max(0.0, felsicThicknessMeters),
                                                          std::max(0.0, basaltThicknessMeters),
                                                          surfaceGravityMetersPerSecondSquared)
        .first;
}

[[nodiscard]] inline double computeMaximumDecompressionSearchDepthMeters(
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    return std::min(1'500'000.0,
                    decompressionMeltMaximumPressurePascals /
                        (mantleEquation.referenceDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared));
}

// Local anhydrous peridotite adiabatic decompression melt column thickness [m] (McKenzie & Bickle 1988; White &
// McKenzie 1995; Katz, Spiegelman & Langmuir 2003; Stolper, Walker, Hager & Hays 1981 3.5 GPa neutral buoyancy).
[[nodiscard]] inline double computeAdiabaticDecompressionMeltMeters(
    double mantlePotentialTemperatureKelvin, double effectiveThermalLidMeters, double basaltThicknessMeters,
    double felsicThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(mantlePotentialTemperatureKelvin > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(effectiveThermalLidMeters >= 0.0)) {
        return 0.0;
    }
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const double maximumSearchDepthMeters =
        computeMaximumDecompressionSearchDepthMeters(surfaceGravityMetersPerSecondSquared);
    if (!(effectiveThermalLidMeters < maximumSearchDepthMeters)) {
        return 0.0;
    }
    const double adiabatExponentPerMeter =
        (mantleEquation.thermalExpansionCoefficientPerKelvin * surfaceGravityMetersPerSecondSquared) /
        mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    const auto& solidus = mantleEquation.solidus;
    const double inversePressureScale = 1.0 / solidus.pressureScalePascals;
    const double clampedFelsic = std::max(0.0, felsicThicknessMeters);
    const double clampedBasalt = std::max(0.0, basaltThicknessMeters);
    const double logRatio = std::log(mantlePotentialTemperatureKelvin / solidus.referenceTemperatureKelvin);
    const double lidPressure =
        detail::evaluateLithostaticPressureAndGradient(effectiveThermalLidMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double lidLogCurve = solidus.exponent * std::log1p(lidPressure * inversePressureScale) -
                               adiabatExponentPerMeter * effectiveThermalLidMeters;
    if (!(lidLogCurve < logRatio)) {
        return 0.0;
    }
    const double maximumDepthPressure =
        detail::evaluateLithostaticPressureAndGradient(maximumSearchDepthMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double maximumDepthLogCurve = solidus.exponent * std::log1p(maximumDepthPressure * inversePressureScale) -
                                        adiabatExponentPerMeter * maximumSearchDepthMeters;
    const double solidusDepthMeters = detail::solveLogSpaceSolidusCrossingDepthMeters(
        logRatio, effectiveThermalLidMeters, maximumSearchDepthMeters, lidLogCurve, maximumDepthLogCurve, clampedFelsic,
        clampedBasalt, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter);
    if (!(solidusDepthMeters > effectiveThermalLidMeters)) {
        return 0.0;
    }
    return detail::integrateDecompressionColumnPairMeters(
        mantlePotentialTemperatureKelvin, 0.0, effectiveThermalLidMeters, solidusDepthMeters, clampedBasalt,
        clampedFelsic, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter)[0U];
}

} // namespace derivean::simulation::planetColumns
