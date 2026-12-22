#include "thermodynamics/fn/Mixture.hpp"

#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/fn/RecoverVolumeEnergyInternal.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {

[[nodiscard]] double estimateInitialPressurePascals(const ZeroPressureAnchor& anchor, double maximumPressure,
                                                    double targetVolumeCubicMeters) noexcept {
    const double meanBulkModulus = anchor.effectiveBulkModulusPascals;
    const double meanDerivative = anchor.effectiveBulkModulusDerivative;
    const double compressionRatio = anchor.volumeCubicMeters / targetVolumeCubicMeters;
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

[[nodiscard]] std::expected<std::pair<double, double>, ThermodynamicError> solveColdStartPressureAndTemperature(
    const BoundComposition& composition, double volumeCubicMeters, double internalEnergyJoules) {
    using enum ThermodynamicFailure;
    const ZeroPressureAnchor zeroAnchor = evaluateZeroPressureAnchor(composition, internalEnergyJoules);
    if (zeroAnchor.temperatureKelvin > composition.maximumTemperatureKelvin) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("Recovered {} K exceeds maximum supported temperature {} K",
                                           zeroAnchor.temperatureKelvin, composition.maximumTemperatureKelvin),
                               temperatureLimitingComponents(composition, zeroAnchor.temperatureKelvin)});
    }
    if (!(zeroAnchor.volumeCubicMeters > volumeCubicMeters)) {
        return std::pair<double, double>{0.0, zeroAnchor.temperatureKelvin};
    }

    const double maximumPressure = composition.maximumPressurePascals;
    if (maximumPressure <= 0.0) {
        return std::unexpected(detail::makePressureLimitError(composition, volumeCubicMeters));
    }

    double lowerPressure = 0.0;
    double upperPressure = estimateInitialPressurePascals(zeroAnchor, maximumPressure, volumeCubicMeters);
    VolumeTemperatureDerivative guessEvaluation =
        evaluateVolumeTemperatureAndDerivativeAtPressure(composition, upperPressure, internalEnergyJoules);
    double guessResidual = guessEvaluation.volumeCubicMeters - volumeCubicMeters;

    if (guessResidual > 0.0) {
        lowerPressure = upperPressure;
        while (guessResidual > 0.0 && upperPressure < maximumPressure) {
            upperPressure = std::min(maximumPressure, upperPressure * 2.0);
            guessEvaluation =
                evaluateVolumeTemperatureAndDerivativeAtPressure(composition, upperPressure, internalEnergyJoules);
            guessResidual = guessEvaluation.volumeCubicMeters - volumeCubicMeters;
            if (guessResidual > 0.0) {
                lowerPressure = upperPressure;
            }
        }
        if (guessResidual > 0.0) {
            return std::unexpected(detail::makePressureLimitError(composition, volumeCubicMeters));
        }
    }

    return detail::solveBracketedCanonicalPressureAndTemperature(composition, lowerPressure, upperPressure,
                                                                 upperPressure, guessEvaluation, volumeCubicMeters,
                                                                 internalEnergyJoules);
}

struct RecoveredPressureTemperature {
    BoundComposition composition;
    double pressurePascals = 0.0;
    double temperatureKelvin = 0.0;
};

[[nodiscard]] std::expected<RecoveredPressureTemperature, ThermodynamicError> solvePressureAndTemperature(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules, double warmStartPressurePascals = -1.0) {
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

    const auto recovered =
        (warmStartPressurePascals > 0.0 && std::isfinite(warmStartPressurePascals) &&
         composition->maximumPressurePascals > 0.0)
            ? detail::solveWarmStartPressureAndTemperature(*composition, warmStartPressurePascals, volumeCubicMeters,
                                                           internalEnergyJoules)
            : solveColdStartPressureAndTemperature(*composition, volumeCubicMeters, internalEnergyJoules);
    if (!recovered) {
        return std::unexpected(recovered.error());
    }

    const double solvedPressurePascals = recovered->first;
    const double solvedTemperatureKelvin = recovered->second;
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
    double internalEnergyJoules, double warmStartPressurePascals) {
    using enum ThermodynamicFailure;
    const auto solved = solvePressureAndTemperature(components, validatedLaws, volumeCubicMeters, internalEnergyJoules,
                                                    warmStartPressurePascals);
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
