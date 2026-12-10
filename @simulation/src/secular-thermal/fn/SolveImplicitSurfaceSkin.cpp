#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

ImplicitSurfaceSkinSolution solveImplicitSurfaceSkinTemperatureKelvin(
    double previousSurfaceTemperatureKelvin, double mantlePotentialTemperatureKelvin, double mantleMeltFraction,
    double absorbedSolarFluxWattsPerSquareMeter, double maximumAllowableGeothermalFluxWattsPerSquareMeter,
    double stepDeltaSeconds) noexcept {
    if (!std::isfinite(previousSurfaceTemperatureKelvin) || !std::isfinite(mantlePotentialTemperatureKelvin) ||
        !std::isfinite(mantleMeltFraction) || !std::isfinite(absorbedSolarFluxWattsPerSquareMeter) ||
        !std::isfinite(maximumAllowableGeothermalFluxWattsPerSquareMeter) || !std::isfinite(stepDeltaSeconds) ||
        stepDeltaSeconds <= 0.0 || absorbedSolarFluxWattsPerSquareMeter < 0.0 ||
        maximumAllowableGeothermalFluxWattsPerSquareMeter < 0.0) {
        return ImplicitSurfaceSkinSolution{};
    }

    const double baseTemperature = std::max(minimumPhysicalTemperatureKelvin, previousSurfaceTemperatureKelvin);
    const double skinRatePerKelvin = surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin / stepDeltaSeconds;
    const auto exchangeParameters =
        buildMantleSurfaceExchangeParameters(mantlePotentialTemperatureKelvin, mantleMeltFraction);

    struct ResidualSample {
        double residual = 0.0;
        double derivative = 0.0;
        double geothermalFlux = 0.0;
        double outgoingFlux = 0.0;
    };

    const auto evaluateAtDelta = [&](double deltaTemperature) noexcept -> ResidualSample {
        const double candidateTemperature = baseTemperature + deltaTemperature;
        double negativeGeothermalDerivative = 0.0;
        const double geothermalFlux = evaluateMantleGeothermalHeatFlux(
            exchangeParameters, candidateTemperature, maximumAllowableGeothermalFluxWattsPerSquareMeter,
            &negativeGeothermalDerivative);
        double outgoingDerivative = 0.0;
        const double outgoingFlux =
            evaluateSurfaceOutgoingLongwaveFlux(exchangeParameters, candidateTemperature, &outgoingDerivative);
        return ResidualSample{
            .residual = skinRatePerKelvin * deltaTemperature + outgoingFlux - geothermalFlux -
                        absorbedSolarFluxWattsPerSquareMeter,
            .derivative = skinRatePerKelvin + outgoingDerivative + negativeGeothermalDerivative,
            .geothermalFlux = geothermalFlux,
            .outgoingFlux = outgoingFlux,
        };
    };

    const auto computePhysicalFluxTolerance = [&](const ResidualSample& sample) noexcept {
        // Scale strictly against real physical fluxes (never C_skin * T / dt, which explodes as dt -> 0).
        const double fluxScale = std::max({
            1.0,
            absorbedSolarFluxWattsPerSquareMeter,
            sample.outgoingFlux,
            sample.geothermalFlux,
        });
        return 1.0e-11 * fluxScale;
    };

    const auto isFiniteSample = [](const ResidualSample& sample) noexcept {
        return std::isfinite(sample.residual) && std::isfinite(sample.outgoingFlux) &&
               std::isfinite(sample.geothermalFlux);
    };

    const double minimumDelta = minimumPhysicalTemperatureKelvin - baseTemperature;
    double lowDelta = minimumDelta;
    double highDelta = std::max({mantlePotentialTemperatureKelvin, baseTemperature, 4500.0}) - baseTemperature;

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
            .geothermalHeatFluxWattsPerSquareMeter = sample.geothermalFlux,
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
                return ImplicitSurfaceSkinSolution{
                    .converged = true,
                    .surfaceTemperatureKelvin = minimumPhysicalTemperatureKelvin,
                    .surfaceTemperatureDeltaKelvin = lowDelta,
                    .geothermalHeatFluxWattsPerSquareMeter = lowSample.geothermalFlux,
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
            converged = std::abs(sample.residual) <= 1.0e-9 * std::max({1.0, absorbedSolarFluxWattsPerSquareMeter,
                                                                        sample.outgoingFlux, sample.geothermalFlux});
            break;
        }
    }

    const double solvedSurfaceTemperatureKelvin = baseTemperature + deltaEstimate;
    return ImplicitSurfaceSkinSolution{
        .converged = converged && isFiniteSample(sample) && std::isfinite(solvedSurfaceTemperatureKelvin),
        .surfaceTemperatureKelvin = solvedSurfaceTemperatureKelvin,
        .surfaceTemperatureDeltaKelvin = deltaEstimate,
        .geothermalHeatFluxWattsPerSquareMeter = sample.geothermalFlux,
        .outgoingLongwaveFluxWattsPerSquareMeter = sample.outgoingFlux,
    };
}

} // namespace derivean::simulation::secularThermal
