#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"

#include "crack-bridge-rupture/fn/MeasureCrackBridgeUnloading.hpp"
#include "crack-bridge-tension/fn/EvaluateLocalCrackBridgeSection.hpp"
#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <cmath>

namespace derivean::simulation::crackBridgeRupture {

std::optional<CrackBridgeRupture> evaluateCrackBridgeRupture(double driverStiffnessNewtonsPerMeter,
    double intactStiffnessNewtonsPerMeter, double bondedAreaSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept {
    const auto bridge = crackBridgeTension::evaluateLocalCrackBridgeSection(
        bondedAreaSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, tensileStrengthPascals);
    if (!bridge) return std::nullopt;
    const double bridgeStiffness = bridge->stiffnessNewtonsPerMeter;
    const double dryStiffnessSum = driverStiffnessNewtonsPerMeter + intactStiffnessNewtonsPerMeter;
    const double closedStiffnessSum = dryStiffnessSum + bridgeStiffness;
    if (driverStiffnessNewtonsPerMeter <= 0.0 || intactStiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(requestedEndDisplacementMeters) || requestedEndDisplacementMeters < 0.0 ||
        !std::isfinite(closedStiffnessSum)) return std::nullopt;

    const double closedOpeningFraction = driverStiffnessNewtonsPerMeter / closedStiffnessSum;
    const double dryOpeningFraction = driverStiffnessNewtonsPerMeter / dryStiffnessSum;
    const double openingBefore = bridge->openingLimitMeters;
    const double bridgeForceAtLimit = bridge->forceLimitNewtons;
    const double intactForceAtLimit = intactStiffnessNewtonsPerMeter * openingBefore;
    // Compare in actuator coordinates so a query at the reported displacement sees the rupture.
    const double limitEndDisplacement = openingBefore +
        (bridgeForceAtLimit / driverStiffnessNewtonsPerMeter + intactForceAtLimit / driverStiffnessNewtonsPerMeter);
    const bool ruptured = bridgeStiffness > 0.0 && requestedEndDisplacementMeters >= limitEndDisplacement;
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
        // Hold the actuator at the event displacement. Removing the bridge unloads the driver,
        // which increases the opening and force on the intact path.
        const auto unloading = measureCrackBridgeUnloading(
            driverStiffnessNewtonsPerMeter, intactStiffnessNewtonsPerMeter, bridgeForceAtLimit);
        result.event = CrackBridgeRuptureEvent{
            .endDisplacementMeters = limitEndDisplacement,
            .bridgeForceBeforeNewtons = bridgeForceAtLimit,
            .intactForceBeforeNewtons = intactForceAtLimit,
            .intactForceIncreaseNewtons = unloading.neighborForceIncreaseNewtons,
            .additionalOpeningBeforeMeters = openingBefore,
            .openingIncreaseMeters = unloading.openingIncreaseMeters,
            .separationWorkJoules = 0.5 * (bridgeForceAtLimit / bridgeStiffness) * bridgeForceAtLimit,
            .excessReleaseJoules = unloading.excessReleaseJoules,
        };
        const double workBefore = 0.5 * (intactForceAtLimit + bridgeForceAtLimit) * limitEndDisplacement;
        const double meanForceAfter = 0.5 * (intactForceAtLimit + unloading.neighborForceIncreaseNewtons) +
            0.5 * result.intactForceNewtons;
        result.actuatorWorkJoules = workBefore + meanForceAfter * (requestedEndDisplacementMeters - limitEndDisplacement);
    }
    if (!std::isfinite(result.actuatorWorkJoules) || !std::isfinite(result.elasticEnergyJoules) ||
        (result.event && (!std::isfinite(result.event->separationWorkJoules) ||
            !std::isfinite(result.event->excessReleaseJoules)))) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::crackBridgeRupture
