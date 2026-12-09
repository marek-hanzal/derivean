#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"

#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::crackBridgeTension {

std::optional<CrackBridgeTension> evaluateCrackBridgeTension(
    double connectorStiffnessNewtonsPerMeter, double stripStiffnessNewtonsPerMeter,
    std::span<const double> bondedAreasSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept {
    if (bondedAreasSquareMeters.empty() || !std::isfinite(connectorStiffnessNewtonsPerMeter + 2.0 * stripStiffnessNewtonsPerMeter) ||
        connectorStiffnessNewtonsPerMeter <= 0.0 || stripStiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(stiffnessPerAreaNewtonsPerCubicMeter) || stiffnessPerAreaNewtonsPerCubicMeter <= 0.0 ||
        !std::isfinite(tensileStrengthPascals) || tensileStrengthPascals <= 0.0 ||
        !std::isfinite(requestedEndDisplacementMeters) || requestedEndDisplacementMeters < 0.0) return std::nullopt;

    double bridgeComplianceMetersPerNewton = 0.0;
    double smallestBondedAreaSquareMeters = std::numeric_limits<double>::infinity();
    for (const double area : bondedAreasSquareMeters) {
        const double stiffness = stiffnessPerAreaNewtonsPerCubicMeter * area;
        if (!std::isfinite(stiffness) || stiffness <= 0.0) return std::nullopt;
        bridgeComplianceMetersPerNewton += 1.0 / stiffness;
        smallestBondedAreaSquareMeters = std::min(smallestBondedAreaSquareMeters, area);
    }

    const double elasticStripStiffness = 1.0 / (1.0 / stripStiffnessNewtonsPerMeter + bridgeComplianceMetersPerNewton);
    const double tensileLimitNewtons = tensileStrengthPascals * smallestBondedAreaSquareMeters;
    if (!std::isfinite(elasticStripStiffness) || elasticStripStiffness <= 0.0 ||
        !std::isfinite(tensileLimitNewtons) || tensileLimitNewtons <= 0.0) return std::nullopt;
    const parallelBrittleBonds::ParallelBondLoading loading{
        connectorStiffnessNewtonsPerMeter, {elasticStripStiffness, stripStiffnessNewtonsPerMeter}, {}};
    const auto sample = [&](double displacementMeters) {
        return parallelBrittleBonds::sampleIntactParallelBondLoading(loading, displacementMeters, 0.0);
    };
    const double bridgeForcePerMeter = sample(1.0).supportForceNewtons[0];
    if (!std::isfinite(bridgeForcePerMeter) || bridgeForcePerMeter <= 0.0) return std::nullopt;
    const double limitingDisplacementMeters = tensileLimitNewtons / bridgeForcePerMeter;
    const bool reachesLimit = requestedEndDisplacementMeters >= limitingDisplacementMeters;
    const double testedDisplacementMeters = std::min(requestedEndDisplacementMeters, limitingDisplacementMeters);
    const auto equilibrium = sample(testedDisplacementMeters);
    const double bridgeForceNewtons = equilibrium.supportForceNewtons[0];
    const double neighborForceNewtons = equilibrium.supportForceNewtons[1];
    const double connectorForceNewtons = bridgeForceNewtons + neighborForceNewtons;
    const double externalWorkJoules = 0.5 * connectorForceNewtons * testedDisplacementMeters;
    const double elasticEnergyJoules = 0.5 * (
        connectorForceNewtons * (connectorForceNewtons / connectorStiffnessNewtonsPerMeter) +
        neighborForceNewtons * (neighborForceNewtons / stripStiffnessNewtonsPerMeter) +
        bridgeForceNewtons * (bridgeForceNewtons / elasticStripStiffness));
    const double bridgeExtensionMeters = bridgeForceNewtons * bridgeComplianceMetersPerNewton;
    const double peakBridgeStressPascals = bridgeForceNewtons / smallestBondedAreaSquareMeters;
    if (!std::isfinite(externalWorkJoules) || !std::isfinite(elasticEnergyJoules) ||
        !std::isfinite(bridgeExtensionMeters) || !std::isfinite(peakBridgeStressPascals)) return std::nullopt;

    return CrackBridgeTension{
        .reachedTensileLimit = reachesLimit,
        .testedEndDisplacementMeters = testedDisplacementMeters,
        .bridgeForceNewtons = bridgeForceNewtons,
        .peakBridgeStressPascals = peakBridgeStressPascals,
        .bridgeExtensionMeters = bridgeExtensionMeters,
        .externalWorkJoules = externalWorkJoules,
        .elasticEnergyJoules = elasticEnergyJoules,
    };
}

} // namespace derivean::simulation::crackBridgeTension
