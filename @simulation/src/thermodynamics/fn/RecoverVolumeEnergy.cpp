// Cohesive volume-energy state recovery owner (~255 lines): inverts cell (V, U) into equilibrium (P, T)
// and phase inventory using monotone Newton-bisection and cached melting-band bounds.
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
        const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, 0.0);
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

// Safeguarded analytical Newton-Raphson with strict bracket maintenance (quadratic convergence in ~3-4 evaluations,
// unconditionally safeguarded by bisection if a phase-boundary kink slows residual reduction).
std::pair<double, double> solveBracketedPressureAndTemperature(double lowerPressure, double upperPressure,
                                                               double initialPressure,
                                                               const VolumeTemperatureDerivative& initialEval,
                                                               double targetVolumeCubicMeters,
                                                               const auto& evaluateAtPressure) {
    const double volumeTolerance = 2.0 * machineEpsilon * targetVolumeCubicMeters;
    double currentPressure = initialPressure;
    VolumeTemperatureDerivative currentEval = initialEval;
    double previousAbsResidual = std::numeric_limits<double>::infinity();
    bool previousWasNewton = false;

    for (unsigned iteration = 0U; iteration < 64U; ++iteration) {
        const double residual = currentEval.volumeCubicMeters - targetVolumeCubicMeters;
        const double absResidual = std::abs(residual);
        if (absResidual <= volumeTolerance) {
            return {currentPressure, currentEval.temperatureKelvin};
        }
        if (residual > 0.0) {
            lowerPressure = std::max(lowerPressure, currentPressure);
        } else {
            upperPressure = std::min(upperPressure, currentPressure);
        }
        const double span = upperPressure - lowerPressure;
        const double pressureTolerance = 2.0 * machineEpsilon * std::abs(currentPressure) + 1.0e-12;
        if (span <= pressureTolerance) {
            return {currentPressure, currentEval.temperatureKelvin};
        }

        double nextPressure = 0.5 * (lowerPressure + upperPressure);
        bool usedNewton = false;
        const double derivative = currentEval.volumePressureDerivativeCubicMetersPerPascal;
        const bool newtonProgressing = !previousWasNewton || (absResidual <= 0.5 * previousAbsResidual);
        if (newtonProgressing && std::isfinite(derivative) && derivative < 0.0) {
            const double newtonCandidate = currentPressure - residual / derivative;
            if (std::isfinite(newtonCandidate) && newtonCandidate > lowerPressure && newtonCandidate < upperPressure) {
                nextPressure = newtonCandidate;
                usedNewton = true;
            }
        }
        if (nextPressure == currentPressure) {
            return {currentPressure, currentEval.temperatureKelvin};
        }
        previousAbsResidual = absResidual;
        previousWasNewton = usedNewton;
        currentPressure = nextPressure;
        currentEval = evaluateAtPressure(currentPressure);
    }
    return {currentPressure, currentEval.temperatureKelvin};
}

struct RecoveredPressureTemperature {
    BoundComposition composition;
    double pressurePascals = 0.0;
    double temperatureKelvin = 0.0;
};

std::expected<RecoveredPressureTemperature, ThermodynamicError> solvePressureAndTemperature(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(volumeCubicMeters) || volumeCubicMeters <= 0.0 || !std::isfinite(internalEnergyJoules)) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "Require positive finite volume in m^3 and finite internal energy in J"});
    }
    const auto composition = bindComposition(components, validatedLaws);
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
        const auto evaluateAtPressure = [&](double pressurePascals) {
            return evaluateVolumeTemperatureAndDerivativeAtPressure(*composition, pressurePascals,
                                                                    internalEnergyJoules);
        };

        double lowerPressure = 0.0;
        double upperPressure =
            estimateInitialPressurePascals(*composition, temperatureAtZero, volumeAtZero, volumeCubicMeters);
        VolumeTemperatureDerivative guessEvaluation = evaluateAtPressure(upperPressure);
        double guessResidual = guessEvaluation.volumeCubicMeters - volumeCubicMeters;

        if (guessResidual > 0.0) {
            lowerPressure = upperPressure;
            while (guessResidual > 0.0 && upperPressure < maximumPressure) {
                upperPressure = std::min(maximumPressure, upperPressure * 2.0);
                guessEvaluation = evaluateAtPressure(upperPressure);
                guessResidual = guessEvaluation.volumeCubicMeters - volumeCubicMeters;
                if (guessResidual > 0.0) {
                    lowerPressure = upperPressure;
                }
            }
            if (guessResidual > 0.0) {
                const double beyondLimit = std::nextafter(maximumPressure, std::numeric_limits<double>::infinity());
                return std::unexpected(
                    ThermodynamicError{unsupportedState,
                                       std::format("Occupied volume {} m^3 exceeds maximum supported pressure {} Pa",
                                                   volumeCubicMeters, maximumPressure),
                                       pressureLimitingComponents(*composition, beyondLimit)});
            }
        }

        if (guessResidual == 0.0) {
            solvedPressurePascals = upperPressure;
            solvedTemperatureKelvin = guessEvaluation.temperatureKelvin;
        } else {
            const auto [pressure, temperature] = solveBracketedPressureAndTemperature(
                lowerPressure, upperPressure, upperPressure, guessEvaluation, volumeCubicMeters, evaluateAtPressure);
            solvedPressurePascals = pressure;
            solvedTemperatureKelvin = temperature;
        }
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
    return RecoveredPressureTemperature{*composition, solvedPressurePascals, solvedTemperatureKelvin};
}
} // namespace

std::expected<double, ThermodynamicError> recoverPressureFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules) {
    const auto solved = solvePressureAndTemperature(components, validatedLaws, volumeCubicMeters, internalEnergyJoules);
    if (!solved) {
        return std::unexpected(solved.error());
    }
    return solved->pressurePascals;
}

std::expected<ThermodynamicState, ThermodynamicError> recoverFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules) {
    using enum ThermodynamicFailure;
    const auto solved = solvePressureAndTemperature(components, validatedLaws, volumeCubicMeters, internalEnergyJoules);
    if (!solved) {
        return std::unexpected(solved.error());
    }
    auto state = buildThermodynamicState(solved->composition, solved->pressurePascals, solved->temperatureKelvin,
                                         EvaluationPurpose::occupiedVolume);
    if (!state) {
        return std::unexpected(state.error());
    }
    state->volumeCubicMeters = volumeCubicMeters;
    state->densityKilogramsPerCubicMeter = solved->composition.totalMassKilograms / volumeCubicMeters;
    state->internalEnergyJoules = internalEnergyJoules;
    if (!(state->densityKilogramsPerCubicMeter > 0.0 && std::isfinite(state->densityKilogramsPerCubicMeter))) {
        return std::unexpected(ThermodynamicError{numericalFailure, "Unrepresentable bulk density in kg/m^3"});
    }
    return state;
}

std::expected<ThermodynamicState, ThermodynamicError> recoverFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double volumeCubicMeters,
    double internalEnergyJoules) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(volumeCubicMeters) || volumeCubicMeters <= 0.0 || !std::isfinite(internalEnergyJoules)) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "Require positive finite volume in m^3 and finite internal energy in J"});
    }
    const auto validatedLaws = validateComponentLaws(laws);
    if (!validatedLaws) {
        return std::unexpected(validatedLaws.error());
    }
    return recoverFromVolumeAndEnergy(components, *validatedLaws, volumeCubicMeters, internalEnergyJoules);
}
} // namespace derivean::simulation::thermodynamics
