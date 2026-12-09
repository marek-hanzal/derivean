#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"

#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"
#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <cmath>

namespace derivean::simulation::crackBridgeRupture {

std::optional<CrackBridgeRupture> evaluateCrackBridgeRupture(double driverStiffnessNewtonsPerMeter,
    double intactStiffnessNewtonsPerMeter, double bondedAreaSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept {
    const double bridgeStiffness = bondedAreaSquareMeters * stiffnessPerAreaNewtonsPerCubicMeter;
    const double dryStiffnessSum = driverStiffnessNewtonsPerMeter + intactStiffnessNewtonsPerMeter;
    const double closedStiffnessSum = dryStiffnessSum + bridgeStiffness;
    if (driverStiffnessNewtonsPerMeter <= 0.0 || intactStiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(requestedEndDisplacementMeters) || requestedEndDisplacementMeters < 0.0 ||
        !std::isfinite(closedStiffnessSum)) return std::nullopt;

    const double closedOpeningFraction = driverStiffnessNewtonsPerMeter / closedStiffnessSum;
    const double dryOpeningFraction = driverStiffnessNewtonsPerMeter / dryStiffnessSum;
    const double intactOpening = closedOpeningFraction * requestedEndDisplacementMeters;
    const auto proof = crackBridgeTension::evaluateLocalCrackBridgeTension(
        bondedAreaSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, tensileStrengthPascals, intactOpening);
    if (!proof) return std::nullopt;

    const double intactForceAtLimit = intactStiffnessNewtonsPerMeter * proof->bridgeExtensionMeters;
    const double limitEndDisplacement = proof->bridgeExtensionMeters +
        (proof->bridgeForceNewtons + intactForceAtLimit) / driverStiffnessNewtonsPerMeter;
    const bool ruptured = proof->reachedTensileLimit && requestedEndDisplacementMeters >= limitEndDisplacement;
    const double activeBridgeStiffness = ruptured ? 0.0 : bridgeStiffness;
    const auto final = parallelBrittleBonds::sampleIntactParallelBondLoading(
        {driverStiffnessNewtonsPerMeter, {activeBridgeStiffness, intactStiffnessNewtonsPerMeter}, {}},
        requestedEndDisplacementMeters, 0.0);

    CrackBridgeRupture result{
        .bridgeForceNewtons = final.supportForceNewtons[0],
        .intactForceNewtons = final.supportForceNewtons[1],
        .additionalOpeningMeters = requestedEndDisplacementMeters * (ruptured ? dryOpeningFraction : closedOpeningFraction),
        .actuatorWorkJoules = final.elasticEnergyJoules,
        .elasticEnergyJoules = final.elasticEnergyJoules,
        .event = std::nullopt,
    };
    if (ruptured) {
        const double openingBefore = proof->bridgeExtensionMeters;
        // Hold the actuator at the event displacement. Removing the bridge unloads the driver,
        // which increases the opening and force on the intact path.
        const double openingIncrease = proof->bridgeForceNewtons / dryStiffnessSum;
        const double intactForceIncrease = intactStiffnessNewtonsPerMeter * openingIncrease;
        const double excessRelease = 0.5 * proof->bridgeForceNewtons * openingIncrease;
        result.event = CrackBridgeRuptureEvent{
            .endDisplacementMeters = limitEndDisplacement,
            .bridgeForceBeforeNewtons = proof->bridgeForceNewtons,
            .intactForceBeforeNewtons = intactForceAtLimit,
            .intactForceIncreaseNewtons = intactForceIncrease,
            .additionalOpeningBeforeMeters = openingBefore,
            .openingIncreaseMeters = openingIncrease,
            .separationWorkJoules = proof->elasticEnergyJoules,
            .excessReleaseJoules = excessRelease,
        };
        const double workBefore = 0.5 * (intactForceAtLimit + proof->bridgeForceNewtons) * limitEndDisplacement;
        const double meanForceAfter = 0.5 * (intactForceAtLimit + intactForceIncrease) + 0.5 * result.intactForceNewtons;
        result.actuatorWorkJoules = workBefore + meanForceAfter * (requestedEndDisplacementMeters - limitEndDisplacement);
    }
    if (!std::isfinite(result.actuatorWorkJoules) || !std::isfinite(result.elasticEnergyJoules) ||
        (result.event && !std::isfinite(result.event->excessReleaseJoules))) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::crackBridgeRupture
