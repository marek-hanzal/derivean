#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"

#include "crack-bridge-tension/fn/EvaluateLocalCrackBridgeSection.hpp"
#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::crackBridgeTension {
namespace {

[[nodiscard]] CrackBridgeSection makeCrackBridgeSection(
    double bondedAreaSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter, double tensileStrengthPascals) noexcept {
    return {stiffnessPerAreaNewtonsPerCubicMeter * bondedAreaSquareMeters, tensileStrengthPascals * bondedAreaSquareMeters,
        tensileStrengthPascals / stiffnessPerAreaNewtonsPerCubicMeter};
}

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

} // namespace

std::optional<CrackBridgeTension> evaluateCrackBridgeTension(
    double connectorStiffnessNewtonsPerMeter, double stripStiffnessNewtonsPerMeter,
    std::span<const double> bondedAreasSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept {
    if (bondedAreasSquareMeters.empty() || !std::isfinite(connectorStiffnessNewtonsPerMeter + 2.0 * stripStiffnessNewtonsPerMeter) ||
        connectorStiffnessNewtonsPerMeter <= 0.0 || stripStiffnessNewtonsPerMeter <= 0.0 ||
        !positiveFinite(stiffnessPerAreaNewtonsPerCubicMeter) || !positiveFinite(tensileStrengthPascals) ||
        !std::isfinite(requestedEndDisplacementMeters) || requestedEndDisplacementMeters < 0.0) return std::nullopt;

    double bridgeComplianceMetersPerNewton = 0.0;
    double smallestBondedAreaSquareMeters = std::numeric_limits<double>::infinity();
    double tensileLimitNewtons = std::numeric_limits<double>::infinity();
    for (const double area : bondedAreasSquareMeters) {
        const auto section = makeCrackBridgeSection(area, stiffnessPerAreaNewtonsPerCubicMeter, tensileStrengthPascals);
        if (!positiveFinite(section.stiffnessNewtonsPerMeter)) return std::nullopt;
        bridgeComplianceMetersPerNewton += 1.0 / section.stiffnessNewtonsPerMeter;
        smallestBondedAreaSquareMeters = std::min(smallestBondedAreaSquareMeters, area);
        tensileLimitNewtons = std::min(tensileLimitNewtons, section.forceLimitNewtons);
    }

    const double elasticStripStiffness = 1.0 / (1.0 / stripStiffnessNewtonsPerMeter + bridgeComplianceMetersPerNewton);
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

std::optional<CrackBridgeSection> evaluateLocalCrackBridgeSection(double bondedAreaSquareMeters,
    double stiffnessPerAreaNewtonsPerCubicMeter, double tensileStrengthPascals) noexcept {
    if (!std::isfinite(bondedAreaSquareMeters) || bondedAreaSquareMeters < 0.0 ||
        !positiveFinite(stiffnessPerAreaNewtonsPerCubicMeter) || !positiveFinite(tensileStrengthPascals)) return std::nullopt;
    if (bondedAreaSquareMeters == 0.0) return CrackBridgeSection{};

    const auto section = makeCrackBridgeSection(
        bondedAreaSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, tensileStrengthPascals);
    if (!positiveFinite(section.stiffnessNewtonsPerMeter) || !positiveFinite(section.forceLimitNewtons) ||
        !positiveFinite(section.openingLimitMeters)) return std::nullopt;
    return section;
}

std::optional<CrackBridgeTension> evaluateLocalCrackBridgeTension(double bondedAreaSquareMeters,
    double stiffnessPerAreaNewtonsPerCubicMeter, double tensileStrengthPascals, double requestedOpeningMeters) noexcept {
    const auto section = evaluateLocalCrackBridgeSection(
        bondedAreaSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, tensileStrengthPascals);
    if (!section || !std::isfinite(requestedOpeningMeters) || requestedOpeningMeters < 0.0) return std::nullopt;
    if (bondedAreaSquareMeters == 0.0) return CrackBridgeTension{.testedEndDisplacementMeters = requestedOpeningMeters};

    const bool reachesLimit = requestedOpeningMeters >= section->openingLimitMeters;
    const double opening = std::min(requestedOpeningMeters, section->openingLimitMeters);
    const double force = reachesLimit ? section->forceLimitNewtons : section->stiffnessNewtonsPerMeter * opening;
    const double work = 0.5 * force * opening;
    const double stored = 0.5 * (force / section->stiffnessNewtonsPerMeter) * force;
    if (!std::isfinite(work) || !std::isfinite(stored)) return std::nullopt;

    return CrackBridgeTension{
        .reachedTensileLimit = reachesLimit,
        .testedEndDisplacementMeters = opening,
        .bridgeForceNewtons = force,
        .peakBridgeStressPascals = force / bondedAreaSquareMeters,
        .bridgeExtensionMeters = opening,
        .externalWorkJoules = work,
        .elasticEnergyJoules = stored,
    };
}

} // namespace derivean::simulation::crackBridgeTension
