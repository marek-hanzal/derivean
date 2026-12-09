#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"
#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackBridgeTension::evaluateCrackBridgeTension;

constexpr std::array bondedAreasSquareMeters{1.0, 2.0};
constexpr double connectorStiffnessNewtonsPerMeter = 100.0;
constexpr double stripStiffnessNewtonsPerMeter = 100.0;
constexpr double stiffnessPerAreaNewtonsPerCubicMeter = 200.0;
constexpr double proofDisplacementMeters = 0.03;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
}

[[nodiscard]] bool holdsTensionAndBalancesWork() {
    const auto proof = evaluateCrackBridgeTension(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter,
        bondedAreasSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, 1.0, proofDisplacementMeters);
    const auto dry = unilateralStripContact::evaluateUnilateralStripContact(
        connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, proofDisplacementMeters);
    if (!proof || !dry) return false;
    // The bridge compliances are 1/200 and 1/400 m/N. With the cut strip's compliance
    // of 1/100 m/N, the shared strip extension is 7/600 m at the 0.03 m end displacement.
    // The cut strip carries 2/3 N and the intact strip 7/6 N.
    return !proof->reachedTensileLimit && proof->testedEndDisplacementMeters == proofDisplacementMeters &&
        near(proof->bridgeForceNewtons, 2.0 / 3.0) && near(proof->peakBridgeStressPascals, 2.0 / 3.0) &&
        near(proof->bridgeExtensionMeters, 0.005) && near(proof->externalWorkJoules, 0.0275) &&
        near(proof->elasticEnergyJoules, 0.0275) && near(dry->totalGapMeters, 0.015) &&
        dry->contactCompressionNewtons == 0.0;
}

[[nodiscard]] bool stopsAtTheSmallestBridge() {
    const auto proof = evaluateCrackBridgeTension(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter,
        bondedAreasSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, 0.4, proofDisplacementMeters);
    return proof && proof->reachedTensileLimit && near(proof->bridgeForceNewtons, 0.4) &&
        near(proof->testedEndDisplacementMeters, 0.018) && near(proof->externalWorkJoules, 0.0099) &&
        near(proof->elasticEnergyJoules, proof->externalWorkJoules);
}

[[nodiscard]] bool requiresAConnectedBondedPathAndStartsStressFree() {
    constexpr std::array disconnectedAreas{1.0, 0.0};
    const auto disconnected = evaluateCrackBridgeTension(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter,
        disconnectedAreas, stiffnessPerAreaNewtonsPerCubicMeter, 1.0, proofDisplacementMeters);
    const auto rested = evaluateCrackBridgeTension(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter,
        bondedAreasSquareMeters, stiffnessPerAreaNewtonsPerCubicMeter, 1.0, 0.0);
    return !disconnected && rested && !rested->reachedTensileLimit && rested->bridgeForceNewtons == 0.0 &&
        rested->bridgeExtensionMeters == 0.0 && rested->elasticEnergyJoules == 0.0;
}

} // namespace

int runCrackBridgeTensionTests() {
    const bool transfers = holdsTensionAndBalancesWork();
    const bool limit = stopsAtTheSmallestBridge();
    const bool connected = requiresAConnectedBondedPathAndStartsStressFree();
    std::printf("[crack bridge tension] tensile transfer and work=%d, limiting face=%d, connected unloaded reference=%d\n",
        transfers, limit, connected);
    return !(transfers && limit && connected);
}

} // namespace derivean::simulation::test
