#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using unilateralStripContact::evaluateUnilateralStripContact;

constexpr double connectorStiffnessNewtonsPerMeter = 100.0;
constexpr double stripStiffnessNewtonsPerMeter = 100.0;
constexpr double pullMeters = 0.03;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
}

[[nodiscard]] bool closesInCompressionAndReopensWithoutTensileContact() {
    const auto open = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, pullMeters);
    const auto closed = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, -pullMeters);
    const auto touching = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, 0.0);
    const auto reopened = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, pullMeters);
    if (!open || !closed || !touching || !reopened) return false;

    // In tension two equal series springs take 0.015 m each and the fractured strip carries zero.
    // In compression the two strips share 0.01 m and the common connectors take the other 0.02 m.
    return near(open->totalGapMeters, 0.015) && open->contactCompressionNewtons == 0.0 &&
        near(open->neighborAxialForceNewtons, 1.5) && near(open->axialEndForceNewtons, 1.5) &&
        closed->totalGapMeters == 0.0 && near(closed->contactCompressionNewtons, 1.0) &&
        near(closed->neighborAxialForceNewtons, -1.0) && near(closed->axialEndForceNewtons, -2.0) &&
        touching->totalGapMeters == 0.0 && touching->contactCompressionNewtons == 0.0 &&
        touching->axialEndForceNewtons == 0.0 && touching->elasticEnergyJoules == 0.0 &&
        reopened->totalGapMeters == open->totalGapMeters && reopened->contactCompressionNewtons == 0.0 &&
        reopened->elasticEnergyJoules == open->elasticEnergyJoules;
}

[[nodiscard]] bool balancesWorkAcrossTheContactTransition() {
    const auto open = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, pullMeters);
    const auto closed = evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, stripStiffnessNewtonsPerMeter, -pullMeters);
    if (!open || !closed) return false;

    // Force varies linearly on either side of zero. Integrate both parts of the displacement path.
    const double unloadWorkJoules = -0.5 * open->axialEndForceNewtons * pullMeters;
    const double compressWorkJoules = -0.5 * closed->axialEndForceNewtons * pullMeters;
    return near(open->elasticEnergyJoules, 0.0225) && near(closed->elasticEnergyJoules, 0.030) &&
        near(unloadWorkJoules + compressWorkJoules, closed->elasticEnergyJoules - open->elasticEnergyJoules) &&
        !evaluateUnilateralStripContact(connectorStiffnessNewtonsPerMeter, 0.0, pullMeters);
}

} // namespace

int runUnilateralStripContactTests() {
    const bool contact = closesInCompressionAndReopensWithoutTensileContact();
    const bool energy = balancesWorkAcrossTheContactTransition();
    std::printf("[unilateral strip contact] open-touch-close-reopen=%d, signed end work=%d\n", contact, energy);
    return !(contact && energy);
}

} // namespace derivean::simulation::test
