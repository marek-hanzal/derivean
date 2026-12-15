#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {
constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

double estimateInitialPressurePascals(const BoundComposition& composition, double temperatureKelvin,
                                      double volumeAtZeroCubicMeters, double targetVolumeCubicMeters) {
    world::CompensatedSum weightedModulus;
    world::CompensatedSum weightedDerivative;
    for (const auto& item : activeComponents(composition)) {
        const auto& equation = *item.equation;
        const double solidusKelvin = solidusTemperatureKelvin(equation, 0.0);
        const double liquidusKelvin = liquidusTemperatureKelvin(equation, 0.0);
        const double liquidFraction = liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
        const double density = densityKilogramsPerCubicMeter(equation, 0.0, temperatureKelvin, liquidFraction);
        const double componentVolume = item.massKilograms / density;
        world::accumulate(weightedModulus, componentVolume * equation.referenceBulkModulusPascals);
        world::accumulate(weightedDerivative, componentVolume * equation.bulkModulusPressureDerivative);
    }
    const double meanBulkModulus = world::combined(weightedModulus) / volumeAtZeroCubicMeters;
    const double meanDerivative = world::combined(weightedDerivative) / volumeAtZeroCubicMeters;
    const double compressionRatio = volumeAtZeroCubicMeters / targetVolumeCubicMeters;
    const double maximumPressure = composition.maximumPressurePascals;
    if (!(meanBulkModulus > 0.0 && compressionRatio > 1.0)) {
        return std::min(1.0e9, maximumPressure);
    }
    double guessPascals = maximumPressure;
    if (meanDerivative > 0.0) {
        const double scaledLogarithm = meanDerivative * std::log(compressionRatio);
        if (scaledLogarithm < 20.0) {
            guessPascals = (meanBulkModulus / meanDerivative) * std::expm1(scaledLogarithm);
        }
    } else {
        guessPascals = meanBulkModulus * std::log(compressionRatio);
    }
    return std::clamp(guessPascals, std::min(1.0, maximumPressure), maximumPressure);
}

// Brent (1971) safeguarded root finder, docs/credits.md#equilibrium-of-condensed-mixtures.
double solveBracketedPressurePascals(double lowerPressure, double lowerResidual, double upperPressure,
                                     double upperResidual, double targetVolumeCubicMeters,
                                     const auto& evaluateResidual) {
    double previousPoint = lowerPressure;
    double previousValue = lowerResidual;
    double currentPoint = upperPressure;
    double currentValue = upperResidual;
    double oppositePoint = previousPoint;
    double oppositeValue = previousValue;
    double stepSize = currentPoint - previousPoint;
    double priorStepSize = stepSize;
    const double volumeTolerance = 2.0 * machineEpsilon * targetVolumeCubicMeters;

    for (unsigned iteration = 0; iteration < 80; ++iteration) {
        if ((currentValue > 0.0 && oppositeValue > 0.0) || (currentValue < 0.0 && oppositeValue < 0.0)) {
            oppositePoint = previousPoint;
            oppositeValue = previousValue;
            stepSize = currentPoint - previousPoint;
            priorStepSize = stepSize;
        }
        if (std::abs(oppositeValue) < std::abs(currentValue)) {
            previousPoint = currentPoint;
            currentPoint = oppositePoint;
            oppositePoint = previousPoint;
            previousValue = currentValue;
            currentValue = oppositeValue;
            oppositeValue = previousValue;
        }
        const double pressureTolerance = 2.0 * machineEpsilon * std::abs(currentPoint) + 1.0e-12;
        const double midpointOffset = 0.5 * (oppositePoint - currentPoint);
        if (std::abs(currentValue) <= volumeTolerance || std::abs(midpointOffset) <= pressureTolerance ||
            currentPoint == oppositePoint) {
            return currentPoint;
        }
        if (std::abs(priorStepSize) >= pressureTolerance && std::abs(previousValue) > std::abs(currentValue)) {
            const double ratio = currentValue / previousValue;
            double numerator = 0.0;
            double denominator = 0.0;
            if (previousPoint == oppositePoint) {
                numerator = 2.0 * midpointOffset * ratio;
                denominator = 1.0 - ratio;
            } else {
                const double inverseRatio = previousValue / oppositeValue;
                const double currentRatio = currentValue / oppositeValue;
                numerator = ratio * (2.0 * midpointOffset * inverseRatio * (inverseRatio - currentRatio) -
                                     (currentPoint - previousPoint) * (currentRatio - 1.0));
                denominator = (inverseRatio - 1.0) * (currentRatio - 1.0) * (ratio - 1.0);
            }
            if (numerator > 0.0) {
                denominator = -denominator;
            }
            numerator = std::abs(numerator);
            const double bound =
                std::min(3.0 * midpointOffset * denominator - std::abs(pressureTolerance * denominator),
                         std::abs(priorStepSize * denominator));
            if (2.0 * numerator < bound) {
                priorStepSize = stepSize;
                stepSize = numerator / denominator;
            } else {
                stepSize = midpointOffset;
                priorStepSize = stepSize;
            }
        } else {
            stepSize = midpointOffset;
            priorStepSize = stepSize;
        }
        previousPoint = currentPoint;
        previousValue = currentValue;
        if (std::abs(stepSize) > pressureTolerance) {
            currentPoint += stepSize;
        } else {
            currentPoint += std::copysign(pressureTolerance, midpointOffset);
        }
        currentValue = evaluateResidual(currentPoint);
    }
    return currentPoint;
}
} // namespace

std::expected<ThermodynamicState, ThermodynamicError> recoverFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double volumeCubicMeters,
    double internalEnergyJoules) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(volumeCubicMeters) || volumeCubicMeters <= 0.0 || !std::isfinite(internalEnergyJoules)) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "Require positive finite volume in m^3 and finite internal energy in J"});
    }
    const auto composition = bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    if (internalEnergyJoules < 0.0) {
        return std::unexpected(ThermodynamicError{
            unsupportedState, std::format("Internal energy {} J is below the 0 K ground state", internalEnergyJoules)});
    }

    const auto [volumeAtZero, temperatureAtZero] =
        evaluateVolumeAndTemperatureAtPressure(*composition, 0.0, internalEnergyJoules);
    if (temperatureAtZero > composition->maximumTemperatureKelvin) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("Recovered {} K exceeds maximum supported temperature {} K",
                                           temperatureAtZero, composition->maximumTemperatureKelvin),
                               temperatureLimitingComponents(*composition, temperatureAtZero)});
    }

    double solvedPressurePascals = 0.0;
    double solvedTemperatureKelvin = temperatureAtZero;
    if (volumeAtZero > volumeCubicMeters) {
        const double maximumPressure = composition->maximumPressurePascals;
        if (maximumPressure <= 0.0) {
            const double beyondLimit = std::nextafter(maximumPressure, std::numeric_limits<double>::infinity());
            return std::unexpected(
                ThermodynamicError{unsupportedState,
                                   std::format("Occupied volume {} m^3 exceeds maximum supported pressure {} Pa",
                                               volumeCubicMeters, maximumPressure),
                                   pressureLimitingComponents(*composition, beyondLimit)});
        }
        const auto residualAtPressure = [&](double pressurePascals) {
            return evaluateVolumeAndTemperatureAtPressure(*composition, pressurePascals, internalEnergyJoules).first -
                   volumeCubicMeters;
        };

        double lowerPressure = 0.0;
        double lowerResidual = volumeAtZero - volumeCubicMeters;
        double upperPressure =
            estimateInitialPressurePascals(*composition, temperatureAtZero, volumeAtZero, volumeCubicMeters);
        double upperResidual = residualAtPressure(upperPressure);

        if (upperResidual > 0.0) {
            lowerPressure = upperPressure;
            lowerResidual = upperResidual;
            while (upperResidual > 0.0 && upperPressure < maximumPressure) {
                upperPressure = std::min(maximumPressure, upperPressure * 2.0);
                upperResidual = residualAtPressure(upperPressure);
                if (upperResidual > 0.0) {
                    lowerPressure = upperPressure;
                    lowerResidual = upperResidual;
                }
            }
            if (upperResidual > 0.0) {
                const double beyondLimit = std::nextafter(maximumPressure, std::numeric_limits<double>::infinity());
                return std::unexpected(
                    ThermodynamicError{unsupportedState,
                                       std::format("Occupied volume {} m^3 exceeds maximum supported pressure {} Pa",
                                                   volumeCubicMeters, maximumPressure),
                                       pressureLimitingComponents(*composition, beyondLimit)});
            }
        } else if (upperResidual < 0.0 && upperPressure > 0.0) {
            const double tightenedLower = 0.9 * upperPressure;
            const double tightenedResidual = residualAtPressure(tightenedLower);
            if (tightenedResidual > 0.0) {
                lowerPressure = tightenedLower;
                lowerResidual = tightenedResidual;
            } else {
                upperPressure = tightenedLower;
                upperResidual = tightenedResidual;
            }
        }

        if (upperResidual == 0.0) {
            solvedPressurePascals = upperPressure;
        } else {
            solvedPressurePascals = solveBracketedPressurePascals(lowerPressure, lowerResidual, upperPressure,
                                                                  upperResidual, volumeCubicMeters, residualAtPressure);
        }
        solvedTemperatureKelvin =
            solveTemperatureForInternalEnergy(*composition, solvedPressurePascals, internalEnergyJoules);
    }

    if (solvedPressurePascals < composition->minimumPressurePascals ||
        solvedPressurePascals > composition->maximumPressurePascals) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("Recovered pressure {} Pa outside [{}, {}] Pa", solvedPressurePascals,
                                           composition->minimumPressurePascals, composition->maximumPressurePascals),
                               pressureLimitingComponents(*composition, solvedPressurePascals)});
    }
    if (solvedTemperatureKelvin > composition->maximumTemperatureKelvin) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("Recovered temperature {} K exceeds maximum supported temperature {} K",
                                           solvedTemperatureKelvin, composition->maximumTemperatureKelvin),
                               temperatureLimitingComponents(*composition, solvedTemperatureKelvin)});
    }

    auto state = buildThermodynamicState(*composition, solvedPressurePascals, solvedTemperatureKelvin,
                                         EvaluationPurpose::occupiedVolume);
    if (!state) {
        return std::unexpected(state.error());
    }
    state->volumeCubicMeters = volumeCubicMeters;
    state->densityKilogramsPerCubicMeter = composition->totalMassKilograms / volumeCubicMeters;
    state->internalEnergyJoules = internalEnergyJoules;
    if (!(state->densityKilogramsPerCubicMeter > 0.0 && std::isfinite(state->densityKilogramsPerCubicMeter))) {
        return std::unexpected(ThermodynamicError{numericalFailure, "Unrepresentable bulk density in kg/m^3"});
    }
    return state;
}
} // namespace derivean::simulation::thermodynamics
