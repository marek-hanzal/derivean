#include "thermodynamics/fn/RecoverVolumeEnergyInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::thermodynamics::detail {
namespace {

constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

} // namespace

// Safeguarded analytical Newton-Raphson with strict bracket maintenance followed by canonical dyadic 1-ULP refinement.
std::expected<std::pair<double, double>, ThermodynamicError> solveBracketedCanonicalPressureAndTemperature(
    const BoundComposition& composition, double lowerPressurePascals, double upperPressurePascals,
    double initialPressurePascals, const VolumeTemperatureDerivative& initialEvaluation, double targetVolumeCubicMeters,
    double internalEnergyJoules) {
    const double volumeTolerance = 2.0 * machineEpsilon * targetVolumeCubicMeters;
    double lowerPressure = lowerPressurePascals;
    double upperPressure = upperPressurePascals;
    double currentPressure = initialPressurePascals;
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
        currentEvaluation =
            evaluateVolumeTemperatureAndDerivativeAtPressure(composition, currentPressure, internalEnergyJoules);
    }
    return refineCanonicalDyadicRoot(composition, currentPressure,
                                     currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                                     targetVolumeCubicMeters, internalEnergyJoules);
}

// Warm-started safeguarded Newton bracketing + canonical dyadic 1-ULP root refinement: exploits V(P, U)
// convexity from the step's deterministic initial pressure while guaranteeing exact bitwise identity with cold.
std::expected<std::pair<double, double>, ThermodynamicError> solveWarmStartPressureAndTemperature(
    const BoundComposition& composition, double warmStartPressurePascals, double volumeCubicMeters,
    double internalEnergyJoules) {
    const double maximumPressure = composition.maximumPressurePascals;
    const double volumeTolerance = 2.0 * machineEpsilon * volumeCubicMeters;
    double currentPressure = std::min(warmStartPressurePascals, maximumPressure);
    double lowerPressure = 0.0;
    double upperPressure = maximumPressure;
    bool hasLowerBracket = false;
    bool hasUpperBracket = false;

    for (unsigned iteration = 0U; iteration < 64U; ++iteration) {
        const VolumeTemperatureDerivative currentEvaluation =
            evaluateVolumeTemperatureAndDerivativeAtPressure(composition, currentPressure, internalEnergyJoules);
        const double residual = currentEvaluation.volumeCubicMeters - volumeCubicMeters;
        if (std::abs(residual) <= volumeTolerance) {
            return refineCanonicalDyadicRoot(composition, currentPressure,
                                             currentEvaluation.volumePressureDerivativeCubicMetersPerPascal,
                                             volumeCubicMeters, internalEnergyJoules);
        }
        if (residual > 0.0) {
            lowerPressure = std::max(lowerPressure, currentPressure);
            hasLowerBracket = true;
            if (currentPressure >= maximumPressure) {
                return std::unexpected(makePressureLimitError(composition, volumeCubicMeters));
            }
        } else {
            upperPressure = std::min(upperPressure, currentPressure);
            hasUpperBracket = true;
            if (currentPressure <= 0.0) {
                return std::pair<double, double>{0.0, currentEvaluation.temperatureKelvin};
            }
        }

        if (hasLowerBracket && hasUpperBracket) {
            return solveBracketedCanonicalPressureAndTemperature(composition, lowerPressure, upperPressure,
                                                                 currentPressure, currentEvaluation, volumeCubicMeters,
                                                                 internalEnergyJoules);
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
            return refineCanonicalDyadicRoot(composition, currentPressure, derivative, volumeCubicMeters,
                                             internalEnergyJoules);
        }
        currentPressure = nextPressure;
    }

    const auto currentEvaluation =
        evaluateVolumeTemperatureAndDerivativeAtPressure(composition, currentPressure, internalEnergyJoules);
    return refineCanonicalDyadicRoot(composition, currentPressure,
                                     currentEvaluation.volumePressureDerivativeCubicMetersPerPascal, volumeCubicMeters,
                                     internalEnergyJoules);
}

} // namespace derivean::simulation::thermodynamics::detail
