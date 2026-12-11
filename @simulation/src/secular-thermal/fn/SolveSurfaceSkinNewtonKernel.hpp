#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

// Shared safeguarded 1D Newton-bisection backward-Euler radiative surface-skin root-finder:
//   (C_skin / dt) * dT + F_OLR(T_base + dT) - q_surface(T_base + dT) - F_solar = 0
// `evaluateSurfaceHeatFlux(candidateTemperatureKelvin, negativeDerivativeOut)` must be monotone non-increasing
// (`negativeDerivativeOut >= 0`) so the residual is strictly increasing with a unique root.
template <typename EvaluateSurfaceHeatFlux>
[[nodiscard]] inline ImplicitSurfaceSkinSolution solveMonotoneSurfaceSkinNewton(
    double previousSurfaceTemperatureKelvin, const MantleSurfaceExchangeParameters& radiativeParameters,
    double absorbedSolarFluxWattsPerSquareMeter, double highReferenceTemperatureKelvin, double stepDeltaSeconds,
    EvaluateSurfaceHeatFlux&& evaluateSurfaceHeatFlux) noexcept {
    if (!std::isfinite(previousSurfaceTemperatureKelvin) || !std::isfinite(absorbedSolarFluxWattsPerSquareMeter) ||
        !std::isfinite(highReferenceTemperatureKelvin) || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        absorbedSolarFluxWattsPerSquareMeter < 0.0) {
        return ImplicitSurfaceSkinSolution{};
    }

    const double baseTemperature = std::max(minimumPhysicalTemperatureKelvin, previousSurfaceTemperatureKelvin);
    const double skinRatePerKelvin = surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin / stepDeltaSeconds;

    struct ResidualSample {
        double residual = 0.0;
        double derivative = 0.0;
        double surfaceHeatFlux = 0.0;
        double outgoingFlux = 0.0;
    };

    const auto evaluateAtDelta = [&](double deltaTemperature) noexcept -> ResidualSample {
        const double candidateTemperature = baseTemperature + deltaTemperature;
        double negativeFluxDerivative = 0.0;
        const double surfaceHeatFlux = evaluateSurfaceHeatFlux(candidateTemperature, negativeFluxDerivative);
        double outgoingDerivative = 0.0;
        const double outgoingFlux =
            evaluateSurfaceOutgoingLongwaveFlux(radiativeParameters, candidateTemperature, &outgoingDerivative);
        return ResidualSample{
            .residual = skinRatePerKelvin * deltaTemperature + outgoingFlux - surfaceHeatFlux -
                        absorbedSolarFluxWattsPerSquareMeter,
            .derivative = skinRatePerKelvin + outgoingDerivative + negativeFluxDerivative,
            .surfaceHeatFlux = surfaceHeatFlux,
            .outgoingFlux = outgoingFlux,
        };
    };

    const auto computePhysicalFluxTolerance = [&](const ResidualSample& sample) noexcept {
        // Scale strictly against real physical fluxes (never C_skin * T / dt, which explodes as dt -> 0).
        const double fluxScale = std::max({
            1.0,
            absorbedSolarFluxWattsPerSquareMeter,
            sample.outgoingFlux,
            std::abs(sample.surfaceHeatFlux),
        });
        return 1.0e-11 * fluxScale;
    };

    const auto isFiniteSample = [](const ResidualSample& sample) noexcept {
        return std::isfinite(sample.residual) && std::isfinite(sample.outgoingFlux) &&
               std::isfinite(sample.surfaceHeatFlux);
    };

    const double minimumDelta = minimumPhysicalTemperatureKelvin - baseTemperature;
    double lowDelta = minimumDelta;
    double highDelta = std::max({highReferenceTemperatureKelvin, baseTemperature, 4500.0}) - baseTemperature;

    double deltaEstimate = 0.0;
    ResidualSample sample = evaluateAtDelta(deltaEstimate);
    if (!isFiniteSample(sample)) {
        return ImplicitSurfaceSkinSolution{};
    }
    if (std::abs(sample.residual) <= computePhysicalFluxTolerance(sample)) {
        return ImplicitSurfaceSkinSolution{
            .converged = true,
            .surfaceTemperatureKelvin = baseTemperature,
            .surfaceTemperatureDeltaKelvin = 0.0,
            .geothermalHeatFluxWattsPerSquareMeter = sample.surfaceHeatFlux,
            .mantleToCrustHeatFluxWattsPerSquareMeter = sample.surfaceHeatFlux,
            .crustMeanTemperatureKelvin = 0.0,
            .outgoingLongwaveFluxWattsPerSquareMeter = sample.outgoingFlux,
        };
    }

    bool bracketedLow = false;
    bool bracketedHigh = false;
    if (sample.residual < 0.0) {
        lowDelta = deltaEstimate;
        bracketedLow = true;
    } else {
        highDelta = deltaEstimate;
        bracketedHigh = true;
    }

    bool converged = false;
    for (int iteration = 0; iteration < 64; ++iteration) {
        double nextDelta = sample.derivative > 0.0 ? (deltaEstimate - sample.residual / sample.derivative) : -1.0;
        if (!bracketedLow && nextDelta <= lowDelta) {
            const ResidualSample lowSample = evaluateAtDelta(lowDelta);
            if (!isFiniteSample(lowSample)) {
                return ImplicitSurfaceSkinSolution{};
            }
            if (lowSample.residual >= 0.0) {
                if (lowSample.residual > computePhysicalFluxTolerance(lowSample)) {
                    return ImplicitSurfaceSkinSolution{};
                }
                return ImplicitSurfaceSkinSolution{
                    .converged = true,
                    .surfaceTemperatureKelvin = minimumPhysicalTemperatureKelvin,
                    .surfaceTemperatureDeltaKelvin = lowDelta,
                    .geothermalHeatFluxWattsPerSquareMeter = lowSample.surfaceHeatFlux,
                    .mantleToCrustHeatFluxWattsPerSquareMeter = lowSample.surfaceHeatFlux,
                    .crustMeanTemperatureKelvin = 0.0,
                    .outgoingLongwaveFluxWattsPerSquareMeter = lowSample.outgoingFlux,
                };
            }
            bracketedLow = true;
        }
        if (!bracketedHigh && nextDelta >= highDelta) {
            while (evaluateAtDelta(highDelta).residual < 0.0 && (baseTemperature + highDelta) < 50000.0) {
                highDelta = std::max(highDelta * 1.5, highDelta + 500.0);
            }
            if (evaluateAtDelta(highDelta).residual < 0.0) {
                return ImplicitSurfaceSkinSolution{};
            }
            bracketedHigh = true;
        }
        if (!(nextDelta > lowDelta && nextDelta < highDelta)) {
            if (!bracketedHigh) {
                while (evaluateAtDelta(highDelta).residual < 0.0 && (baseTemperature + highDelta) < 50000.0) {
                    highDelta = std::max(highDelta * 1.5, highDelta + 500.0);
                }
                if (evaluateAtDelta(highDelta).residual < 0.0) {
                    return ImplicitSurfaceSkinSolution{};
                }
                bracketedHigh = true;
            }
            nextDelta = 0.5 * (lowDelta + highDelta);
        }
        const double stepChange = std::abs(nextDelta - deltaEstimate);
        deltaEstimate = nextDelta;
        sample = evaluateAtDelta(deltaEstimate);
        if (!isFiniteSample(sample)) {
            return ImplicitSurfaceSkinSolution{};
        }
        if (sample.residual < 0.0) {
            lowDelta = deltaEstimate;
            bracketedLow = true;
        } else {
            highDelta = deltaEstimate;
            bracketedHigh = true;
        }
        const double fluxTolerance = computePhysicalFluxTolerance(sample);
        if (std::abs(sample.residual) <= fluxTolerance) {
            converged = true;
            break;
        }
        const double bracketWidth = highDelta - lowDelta;
        const double deltaScale = std::max(std::abs(deltaEstimate), 1.0e-18);
        if (bracketedLow && bracketedHigh &&
            (bracketWidth <= 1.0e-14 * deltaScale || stepChange <= 1.0e-15 * deltaScale)) {
            converged =
                std::abs(sample.residual) <= 1.0e-9 * std::max({1.0, absorbedSolarFluxWattsPerSquareMeter,
                                                                sample.outgoingFlux, std::abs(sample.surfaceHeatFlux)});
            break;
        }
    }

    const double solvedSurfaceTemperatureKelvin = baseTemperature + deltaEstimate;
    return ImplicitSurfaceSkinSolution{
        .converged = converged && isFiniteSample(sample) && std::isfinite(solvedSurfaceTemperatureKelvin),
        .surfaceTemperatureKelvin = solvedSurfaceTemperatureKelvin,
        .surfaceTemperatureDeltaKelvin = deltaEstimate,
        .geothermalHeatFluxWattsPerSquareMeter = sample.surfaceHeatFlux,
        .mantleToCrustHeatFluxWattsPerSquareMeter = sample.surfaceHeatFlux,
        .crustMeanTemperatureKelvin = 0.0,
        .outgoingLongwaveFluxWattsPerSquareMeter = sample.outgoingFlux,
    };
}

} // namespace derivean::simulation::secularThermal
