#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveSurfaceSkinNewtonKernel.hpp"
#include "secular-thermal/schema/ImplicitCrustSurfaceSkinInput.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

// Coupled 2-node backward-Euler solver for bare upper mantle <-> radiative surface skin:
//   H_u(T_u') + dt * q_bare(T_u' - T_s') = targetMantleEnthalpy
//   (C_skin / dt) * (T_s' - T_s0) + F_OLR(T_s') - q_bare(T_u' - T_s') - F_solar = 0
// Strictly obeys the 2nd law of thermodynamics (q > 0 ==> T_u' > T_s') for arbitrary step sizes dt -> infinity.
[[nodiscard]] inline ImplicitSurfaceSkinSolution solveCoupledBareMantleAndSurfaceSkin(
    const ImplicitCrustSurfaceSkinInput& input, double targetMantleEnthalpy) noexcept {
    const double upperTemperature =
        std::max(minimumPhysicalTemperatureKelvin, input.upperMantlePotentialTemperatureKelvin);
    const auto upperLayer = buildMantleLayerThermalParameters(input.upperMantleColumnMassKilogramsPerSquareMeter);
    const double targetMantleTemperature =
        invertMantleLayerTemperatureFastKelvin(targetMantleEnthalpy, upperLayer, upperTemperature);
    if (!std::isfinite(targetMantleTemperature)) {
        return ImplicitSurfaceSkinSolution{};
    }
    const auto exchangeParameters = buildMantleSurfaceExchangeParameters(
        upperTemperature, input.upperMantleMeltFraction, input.surfaceGravityMetersPerSecondSquared);
    const double upperBracketHint =
        std::max({upperTemperature, targetMantleTemperature, input.previousSurfaceTemperatureKelvin});
    double warmMantleHint = targetMantleTemperature;

    return solveMonotoneSurfaceSkinNewton(
        input.previousSurfaceTemperatureKelvin, exchangeParameters, input.absorbedSolarFluxWattsPerSquareMeter,
        upperBracketHint, input.stepDeltaSeconds,
        [&](double candidateSurfaceTemperature, double& negativeFluxDerivativeOut) noexcept {
            if (targetMantleTemperature == candidateSurfaceTemperature) {
                negativeFluxDerivativeOut = exchangeParameters.conductiveFloorConductanceWattsPerSquareMeterKelvin;
                return 0.0;
            }
            double lowTemperature = std::min(candidateSurfaceTemperature, targetMantleTemperature);
            double highTemperature = std::max(candidateSurfaceTemperature, targetMantleTemperature);
            double mantleTemperature = std::clamp(warmMantleHint, lowTemperature, highTemperature);
            const double enthalpyScale = std::max(1.0, std::abs(targetMantleEnthalpy));
            for (int iteration = 0; iteration < 48; ++iteration) {
                const double currentEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
                    mantleTemperature, input.upperMantleColumnMassKilogramsPerSquareMeter);
                double fluxSlope = 0.0;
                const double flux = evaluateBareMantleHeatFluxForTemperatureDifference(
                    exchangeParameters, mantleTemperature - candidateSurfaceTemperature, &fluxSlope);
                const double residual = currentEnthalpy + input.stepDeltaSeconds * flux - targetMantleEnthalpy;
                if (residual < 0.0) {
                    lowTemperature = mantleTemperature;
                } else {
                    highTemperature = mantleTemperature;
                }
                if (std::abs(residual) <= 1.0e-13 * enthalpyScale ||
                    (highTemperature - lowTemperature) <= 1.0e-13 * std::max(1.0, mantleTemperature)) {
                    break;
                }
                const double slope = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                         mantleTemperature, input.upperMantleColumnMassKilogramsPerSquareMeter) +
                                     input.stepDeltaSeconds * fluxSlope;
                const double newtonStep =
                    slope > 0.0 ? (mantleTemperature - residual / slope) : 0.5 * (lowTemperature + highTemperature);
                mantleTemperature = (newtonStep > lowTemperature && newtonStep < highTemperature)
                                        ? newtonStep
                                        : 0.5 * (lowTemperature + highTemperature);
            }
            warmMantleHint = mantleTemperature;
            double fluxSlope = 0.0;
            const double flux = evaluateBareMantleHeatFluxForTemperatureDifference(
                exchangeParameters, mantleTemperature - candidateSurfaceTemperature, &fluxSlope);
            const double enthalpySlope = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                mantleTemperature, input.upperMantleColumnMassKilogramsPerSquareMeter);
            const double denominator = enthalpySlope + input.stepDeltaSeconds * fluxSlope;
            negativeFluxDerivativeOut = denominator > 0.0 ? (fluxSlope * (enthalpySlope / denominator)) : 0.0;
            return flux;
        });
}

} // namespace derivean::simulation::secularThermal
