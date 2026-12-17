// Cohesive volume-energy state recovery owner (513 lines): inverts cell (V, U) into canonical IEEE-754 dyadic
// equilibrium (P, T) and phase inventory using warm-startable Newton bracketing and initial-guess-independent
// 1-ULP dyadic bisection.
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {
constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

ThermodynamicError makePressureLimitError(const BoundComposition& composition, double targetVolumeCubicMeters) {
    const double maximumPressure = composition.maximumPressurePascals;
    const double beyondLimit = std::nextafter(maximumPressure, std::numeric_limits<double>::infinity());
    return ThermodynamicError{ThermodynamicFailure::unsupportedState,
                              std::format("Occupied volume {} m^3 exceeds maximum supported pressure {} Pa",
                                          targetVolumeCubicMeters, maximumPressure),
                              pressureLimitingComponents(composition, beyondLimit)};
}

double estimateInitialPressurePascals(const ZeroPressureAnchor& anchor, double maximumPressure,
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

// Refines any pressure estimate near the root to the unique canonical leaf of the complete IEEE-754 dyadic binary
// tree over [0, 2^63). Expanding the aligned dyadic block [L, R) = [q * 2^k, (q + 1) * 2^k) until
// V(L) > V_target + 6*eps*V_target and V(R) < V_target - 6*eps*V_target guarantees that both cold-start and
// warm-start paths descend through nested dyadic ancestors and evaluate identical midpoints even if SIMD
// transcendentals (Highway Log1p/Exp) introduce a 1-2 ULP local non-monotonicity inside the root crossing band.
std::expected<std::pair<double, double>, ThermodynamicError> refineCanonicalDyadicRoot(
    const BoundComposition& composition, double estimatePressurePascals, double localDerivativeCubicMetersPerPascal,
    double targetVolumeCubicMeters, double internalEnergyJoules) {
    const double maximumPressure = composition.maximumPressurePascals;
    const std::uint64_t maximumPressureBits = std::bit_cast<std::uint64_t>(maximumPressure);
    const double clampedEstimate = std::clamp(estimatePressurePascals, 0.0, maximumPressure);
    const std::uint64_t anchorBits = std::bit_cast<std::uint64_t>(clampedEstimate);
    const double safetyBandVolume = 6.0 * machineEpsilon * targetVolumeCubicMeters;
    const double upperSafetyVolume = targetVolumeCubicMeters + safetyBandVolume;
    const double lowerSafetyVolume = targetVolumeCubicMeters - safetyBandVolume;

    unsigned blockBitWidth = 5U;
    if (std::isfinite(localDerivativeCubicMetersPerPascal) && localDerivativeCubicMetersPerPascal < 0.0 &&
        clampedEstimate > 0.0) {
        const double localUnitInLastPlace =
            std::nextafter(clampedEstimate, std::numeric_limits<double>::infinity()) - clampedEstimate;
        if (localUnitInLastPlace > 0.0) {
            const double halfBandPascals =
                (12.0 * machineEpsilon * targetVolumeCubicMeters) / (-localDerivativeCubicMetersPerPascal);
            const double estimatedUnitsInLastPlace = std::clamp(halfBandPascals / localUnitInLastPlace, 8.0, 1.0e15);
            blockBitWidth = std::clamp<unsigned>(
                static_cast<unsigned>(std::bit_width(static_cast<std::uint64_t>(estimatedUnitsInLastPlace))) + 1U, 3U,
                52U);
        }
    }

    auto evaluateFullAtPressure = [&](double pressurePascals) {
        return evaluateVolumeTemperatureAndDerivativeAtPressure(composition, pressurePascals, internalEnergyJoules);
    };

    std::uint64_t lowerBits = 0U;
    std::uint64_t upperBits = 0U;
    double upperTemperatureKelvin = 0.0;
    ConstantTemperatureVolumeContext constantContext{};
    while (true) {
        if (blockBitWidth >= 63U) {
            blockBitWidth = 63U;
            lowerBits = 0U;
            upperBits = std::uint64_t{1U} << 63U;
            constantContext =
                prepareConstantTemperatureVolumeContext(composition, 0.0, maximumPressure, internalEnergyJoules);
            const auto zeroEvaluation = evaluateFullAtPressure(0.0);
            if (zeroEvaluation.volumeCubicMeters <= targetVolumeCubicMeters) {
                return std::pair<double, double>{0.0, zeroEvaluation.temperatureKelvin};
            }
            break;
        }
        const std::uint64_t blockSize = std::uint64_t{1U} << blockBitWidth;
        lowerBits = anchorBits & ~(blockSize - 1U);
        upperBits = lowerBits + blockSize;

        const double blockLowerPressure = std::bit_cast<double>(lowerBits);
        const double blockUpperPressure = std::bit_cast<double>(std::min(upperBits, maximumPressureBits));
        constantContext = prepareConstantTemperatureVolumeContext(composition, blockLowerPressure, blockUpperPressure,
                                                                  internalEnergyJoules);

        bool lowerSafe = false;
        if (lowerBits == 0U) {
            if (constantContext.valid) {
                const double zeroVolume = evaluateVolumeAtConstantTemperature(composition, constantContext, 0.0);
                if (zeroVolume <= targetVolumeCubicMeters) {
                    return std::pair<double, double>{0.0, constantContext.temperatureKelvin};
                }
            } else {
                const auto zeroEvaluation = evaluateFullAtPressure(0.0);
                if (zeroEvaluation.volumeCubicMeters <= targetVolumeCubicMeters) {
                    return std::pair<double, double>{0.0, zeroEvaluation.temperatureKelvin};
                }
            }
            lowerSafe = true;
        } else {
            const double lowerVolume =
                constantContext.valid
                    ? evaluateVolumeAtConstantTemperature(composition, constantContext, blockLowerPressure)
                    : evaluateFullAtPressure(blockLowerPressure).volumeCubicMeters;
            lowerSafe = lowerVolume > upperSafetyVolume;
        }

        bool upperSafe = false;
        if (upperBits > maximumPressureBits) {
            upperSafe = true;
        } else if (constantContext.valid) {
            const double upperVolume =
                evaluateVolumeAtConstantTemperature(composition, constantContext, blockUpperPressure);
            upperSafe = upperVolume < lowerSafetyVolume;
            if (upperSafe) {
                upperTemperatureKelvin = constantContext.temperatureKelvin;
            }
        } else {
            const auto upperEvaluation = evaluateFullAtPressure(blockUpperPressure);
            upperSafe = upperEvaluation.volumeCubicMeters < lowerSafetyVolume;
            if (upperSafe) {
                upperTemperatureKelvin = upperEvaluation.temperatureKelvin;
            }
        }

        if (lowerSafe && upperSafe) {
            break;
        }
        ++blockBitWidth;
    }

    if (upperBits > maximumPressureBits) {
        const double maximumVolume =
            constantContext.valid ? evaluateVolumeAtConstantTemperature(composition, constantContext, maximumPressure)
                                  : evaluateFullAtPressure(maximumPressure).volumeCubicMeters;
        if (maximumVolume > targetVolumeCubicMeters) {
            return std::unexpected(makePressureLimitError(composition, targetVolumeCubicMeters));
        }
        upperTemperatureKelvin = constantContext.valid ? constantContext.temperatureKelvin
                                                       : evaluateFullAtPressure(maximumPressure).temperatureKelvin;
    }

    double solvedTemperatureKelvin = constantContext.valid ? constantContext.temperatureKelvin : upperTemperatureKelvin;
    for (unsigned step = blockBitWidth; step > 0U; --step) {
        const std::uint64_t halfSpan = std::uint64_t{1U} << (step - 1U);
        const std::uint64_t midpointBits = lowerBits + halfSpan;
        if (midpointBits > maximumPressureBits) {
            upperBits = midpointBits;
            continue;
        }
        const double midpointPressure = std::bit_cast<double>(midpointBits);
        if (constantContext.valid) {
            const double midpointVolume =
                evaluateVolumeAtConstantTemperature(composition, constantContext, midpointPressure);
            if (midpointVolume > targetVolumeCubicMeters) {
                lowerBits = midpointBits;
            } else {
                upperBits = midpointBits;
            }
        } else {
            const auto midpointEvaluation = evaluateFullAtPressure(midpointPressure);
            if (midpointEvaluation.volumeCubicMeters > targetVolumeCubicMeters) {
                lowerBits = midpointBits;
            } else {
                upperBits = midpointBits;
                solvedTemperatureKelvin = midpointEvaluation.temperatureKelvin;
            }
        }
    }

    if (upperBits > maximumPressureBits) {
        return std::unexpected(makePressureLimitError(composition, targetVolumeCubicMeters));
    }
    const double solvedPressurePascals = std::bit_cast<double>(upperBits);
    if (!constantContext.valid) {
        solvedTemperatureKelvin = evaluateFullAtPressure(solvedPressurePascals).temperatureKelvin;
    }
    return std::pair<double, double>{solvedPressurePascals, solvedTemperatureKelvin};
}

// Safeguarded analytical Newton-Raphson with strict bracket maintenance followed by canonical dyadic 1-ULP refinement.
std::expected<std::pair<double, double>, ThermodynamicError> solveBracketedCanonicalPressureAndTemperature(
    const BoundComposition& composition, double lowerPressure, double upperPressure, double initialPressure,
    const VolumeTemperatureDerivative& initialEvaluation, double targetVolumeCubicMeters, double internalEnergyJoules,
    const auto& evaluateAtPressure) {
    const double volumeTolerance = 2.0 * machineEpsilon * targetVolumeCubicMeters;
    double currentPressure = initialPressure;
    VolumeTemperatureDerivative currentEvaluation = initialEvaluation;
    double previousAbsoluteResidual = std::numeric_limits<double>::infinity();
    bool previousWasNewton = false;

    for (unsigned iteration = 0U; iteration < 64U; ++iteration) {
        const double residual = currentEvaluation.volumeCubicMeters - targetVolumeCubicMeters;
        const double absoluteResidual = std::abs(residual);
        if (absoluteResidual <= volumeTolerance) {
            return refineCanonicalDyadicRoot(composition, currentPressure,
                                             currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                                             targetVolumeCubicMeters, internalEnergyJoules);
        }
        if (residual > 0.0) {
            lowerPressure = std::max(lowerPressure, currentPressure);
        } else {
            upperPressure = std::min(upperPressure, currentPressure);
        }
        const double span = upperPressure - lowerPressure;
        const double pressureTolerance = 2.0 * machineEpsilon * std::abs(currentPressure) + 1.0e-12;
        if (span <= pressureTolerance) {
            return refineCanonicalDyadicRoot(composition, currentPressure,
                                             currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                                             targetVolumeCubicMeters, internalEnergyJoules);
        }

        double nextPressure = 0.5 * (lowerPressure + upperPressure);
        bool usedNewton = false;
        const double derivative = currentEvaluation.volumePressureDerivativeCubicMetersPerPascal;
        const bool newtonProgressing = !previousWasNewton || (absoluteResidual <= 0.5 * previousAbsoluteResidual);
        if (newtonProgressing && std::isfinite(derivative) && derivative < 0.0) {
            const double newtonCandidate = currentPressure - residual / derivative;
            if (std::isfinite(newtonCandidate) && newtonCandidate > lowerPressure && newtonCandidate < upperPressure) {
                nextPressure = newtonCandidate;
                usedNewton = true;
            }
        }
        if (nextPressure == currentPressure) {
            return refineCanonicalDyadicRoot(composition, currentPressure, derivative, targetVolumeCubicMeters,
                                             internalEnergyJoules);
        }
        previousAbsoluteResidual = absoluteResidual;
        previousWasNewton = usedNewton;
        currentPressure = nextPressure;
        currentEvaluation = evaluateAtPressure(currentPressure);
    }
    return refineCanonicalDyadicRoot(composition, currentPressure,
                                     currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                                     targetVolumeCubicMeters, internalEnergyJoules);
}

struct RecoveredPressureTemperature {
    BoundComposition composition;
    double pressurePascals = 0.0;
    double temperatureKelvin = 0.0;
};

std::expected<RecoveredPressureTemperature, ThermodynamicError> solvePressureAndTemperature(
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

    const double maximumPressure = composition->maximumPressurePascals;
    const auto evaluateAtPressure = [&](double pressurePascals) {
        return evaluateVolumeTemperatureAndDerivativeAtPressure(*composition, pressurePascals, internalEnergyJoules);
    };

    double solvedPressurePascals = 0.0;
    double solvedTemperatureKelvin = 0.0;

    if (warmStartPressurePascals > 0.0 && std::isfinite(warmStartPressurePascals) && maximumPressure > 0.0) {
        // Warm-started safeguarded Newton bracketing + canonical dyadic 1-ULP root refinement: exploits V(P, U)
        // convexity from the step's deterministic initial pressure while guaranteeing exact bitwise identity with cold.
        const double volumeTolerance = 2.0 * machineEpsilon * volumeCubicMeters;
        double currentPressure = std::min(warmStartPressurePascals, maximumPressure);
        double lowerPressure = 0.0;
        double upperPressure = maximumPressure;
        bool hasLowerBracket = false;
        bool hasUpperBracket = false;
        bool solvedWarmStart = false;

        for (unsigned iteration = 0U; iteration < 64U; ++iteration) {
            const VolumeTemperatureDerivative currentEvaluation = evaluateAtPressure(currentPressure);
            const double residual = currentEvaluation.volumeCubicMeters - volumeCubicMeters;
            if (std::abs(residual) <= volumeTolerance) {
                const auto canonical = refineCanonicalDyadicRoot(
                    *composition, currentPressure, currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                    volumeCubicMeters, internalEnergyJoules);
                if (!canonical) {
                    return std::unexpected(canonical.error());
                }
                solvedPressurePascals = canonical->first;
                solvedTemperatureKelvin = canonical->second;
                solvedWarmStart = true;
                break;
            }
            if (residual > 0.0) {
                lowerPressure = std::max(lowerPressure, currentPressure);
                hasLowerBracket = true;
                if (currentPressure >= maximumPressure) {
                    return std::unexpected(makePressureLimitError(*composition, volumeCubicMeters));
                }
            } else {
                upperPressure = std::min(upperPressure, currentPressure);
                hasUpperBracket = true;
                if (currentPressure <= 0.0) {
                    solvedPressurePascals = 0.0;
                    solvedTemperatureKelvin = currentEvaluation.temperatureKelvin;
                    solvedWarmStart = true;
                    break;
                }
            }

            if (hasLowerBracket && hasUpperBracket) {
                const auto canonical = solveBracketedCanonicalPressureAndTemperature(
                    *composition, lowerPressure, upperPressure, currentPressure, currentEvaluation, volumeCubicMeters,
                    internalEnergyJoules, evaluateAtPressure);
                if (!canonical) {
                    return std::unexpected(canonical.error());
                }
                solvedPressurePascals = canonical->first;
                solvedTemperatureKelvin = canonical->second;
                solvedWarmStart = true;
                break;
            }

            const double derivative = currentEvaluation.volumePressureDerivativeCubicMetersPerPascal;
            const bool hasValidDerivative = std::isfinite(derivative) && derivative < 0.0;
            const double stepScale = (iteration >= 4U) ? 2.0 : 1.0;
            double nextPressure = currentPressure;
            if (residual > 0.0) {
                if (hasValidDerivative) {
                    const double candidate = currentPressure - stepScale * (residual / derivative);
                    nextPressure = (std::isfinite(candidate) && candidate > currentPressure)
                                       ? std::min(maximumPressure, candidate)
                                       : std::min(maximumPressure, std::max(currentPressure * 2.0, 1.0));
                } else {
                    nextPressure = std::min(maximumPressure, std::max(currentPressure * 2.0, 1.0));
                }
            } else {
                if (hasValidDerivative) {
                    const double candidate = currentPressure - stepScale * (residual / derivative);
                    nextPressure = (std::isfinite(candidate) && candidate < currentPressure) ? std::max(0.0, candidate)
                                                                                             : (currentPressure * 0.5);
                } else {
                    nextPressure = currentPressure * 0.5;
                }
                if (nextPressure < 1.0e-9 * currentPressure) {
                    nextPressure = 0.0;
                }
            }
            if (nextPressure == currentPressure) {
                const auto canonical = refineCanonicalDyadicRoot(*composition, currentPressure, derivative,
                                                                 volumeCubicMeters, internalEnergyJoules);
                if (!canonical) {
                    return std::unexpected(canonical.error());
                }
                solvedPressurePascals = canonical->first;
                solvedTemperatureKelvin = canonical->second;
                solvedWarmStart = true;
                break;
            }
            currentPressure = nextPressure;
        }
        if (!solvedWarmStart) {
            const auto currentEvaluation = evaluateAtPressure(currentPressure);
            const auto canonical = refineCanonicalDyadicRoot(
                *composition, currentPressure, currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                volumeCubicMeters, internalEnergyJoules);
            if (!canonical) {
                return std::unexpected(canonical.error());
            }
            solvedPressurePascals = canonical->first;
            solvedTemperatureKelvin = canonical->second;
        }
    } else {
        const ZeroPressureAnchor zeroAnchor = evaluateZeroPressureAnchor(*composition, internalEnergyJoules);
        if (zeroAnchor.temperatureKelvin > composition->maximumTemperatureKelvin) {
            return std::unexpected(
                ThermodynamicError{unsupportedState,
                                   std::format("Recovered {} K exceeds maximum supported temperature {} K",
                                               zeroAnchor.temperatureKelvin, composition->maximumTemperatureKelvin),
                                   temperatureLimitingComponents(*composition, zeroAnchor.temperatureKelvin)});
        }

        solvedPressurePascals = 0.0;
        solvedTemperatureKelvin = zeroAnchor.temperatureKelvin;
        if (zeroAnchor.volumeCubicMeters > volumeCubicMeters) {
            if (maximumPressure <= 0.0) {
                return std::unexpected(makePressureLimitError(*composition, volumeCubicMeters));
            }

            double lowerPressure = 0.0;
            double upperPressure = estimateInitialPressurePascals(zeroAnchor, maximumPressure, volumeCubicMeters);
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
                    return std::unexpected(makePressureLimitError(*composition, volumeCubicMeters));
                }
            }

            const auto canonical = solveBracketedCanonicalPressureAndTemperature(
                *composition, lowerPressure, upperPressure, upperPressure, guessEvaluation, volumeCubicMeters,
                internalEnergyJoules, evaluateAtPressure);
            if (!canonical) {
                return std::unexpected(canonical.error());
            }
            solvedPressurePascals = canonical->first;
            solvedTemperatureKelvin = canonical->second;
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
