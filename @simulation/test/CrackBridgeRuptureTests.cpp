#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackBridgeRupture::evaluateCrackBridgeRupture;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
}

[[nodiscard]] bool holdsUntilTheStrengthLimit() {
    // Bridge and driver each have stiffness 100 N/m, the intact path 50 N/m.
    // End displacement 25 mm opens the bridge by 10 mm, one half of its limiting opening.
    const auto held = evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, 0.025);
    const auto dry = evaluateCrackBridgeRupture(100.0, 50.0, 0.0, 200.0, 4.0, 0.1);
    return held && !held->event && near(held->additionalOpeningMeters, 0.01) &&
        near(held->bridgeForceNewtons, 1.0) && near(held->intactForceNewtons, 0.5) &&
        near(held->actuatorWorkJoules, 0.01875) && near(held->elasticEnergyJoules, 0.01875) &&
        dry && !dry->event && dry->bridgeForceNewtons == 0.0 && near(dry->additionalOpeningMeters, 1.0 / 15.0) &&
        near(dry->actuatorWorkJoules, 1.0 / 6.0) &&
        !evaluateCrackBridgeRupture(100.0, 50.0, -0.5, 200.0, 4.0, 0.1) &&
        !evaluateCrackBridgeRupture(0.0, 50.0, 0.5, 200.0, 4.0, 0.1);
}

[[nodiscard]] bool resolvesTheBridgeOpeningThroughTheFrame() {
    const auto justBelow = evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, std::nextafter(0.05, 0.0));
    const auto atBreak = evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, 0.05);
    const auto compliant = evaluateCrackBridgeRupture(1.0e-100, 1.0e100, 1.0, 1.0e100, 1.0e305, 1.0e105);
    // This actuator limit is exactly 5 m, even though rounding the local opening separately can miss it.
    const auto exactLimit = evaluateCrackBridgeRupture(1.0, 2.0, 0.5, 6.0, 5.0, 5.0);
    // In the scaled fixture the lips open 5e-96 m, while the actuator moves 1e105 m.
    return justBelow && !justBelow->event && atBreak && atBreak->event &&
        exactLimit && exactLimit->event && exactLimit->event->endDisplacementMeters == 5.0 &&
        compliant && !compliant->event && near(compliant->bridgeForceNewtons / 50000.0, 1.0) &&
        near(compliant->elasticEnergyJoules / 5.0e109, 1.0);
}

[[nodiscard]] bool separatesAndRedistributesAtFixedActuator() {
    const auto failed = evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, 0.1);
    if (!failed || !failed->event) return false;
    const auto& event = *failed->event;
    const auto atBreak = evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, event.endDisplacementMeters);
    if (!atBreak || !atBreak->event) return false;

    // At 50 mm actuator displacement the bridge opens 20 mm, exerting its limit of 2 N.
    // Elastic energy is 0.075 J before and 1/24 J after. The driver does no work during the jump.
    // A further 50 mm of pull on the surviving frame adds 0.125 J.
    return near(event.endDisplacementMeters, 0.05) && near(event.additionalOpeningBeforeMeters, 0.02) &&
        near(event.bridgeForceBeforeNewtons, 2.0) && near(event.intactForceBeforeNewtons, 1.0) &&
        near(event.intactForceIncreaseNewtons, 2.0 / 3.0) && near(event.openingIncreaseMeters, 1.0 / 75.0) &&
        near(atBreak->additionalOpeningMeters, 1.0 / 30.0) && near(atBreak->intactForceNewtons, 5.0 / 3.0) &&
        atBreak->bridgeForceNewtons == 0.0 && failed->bridgeForceNewtons == 0.0 &&
        near(event.separationWorkJoules, 0.02) && near(event.excessReleaseJoules, 1.0 / 75.0) &&
        near(atBreak->actuatorWorkJoules, 0.075) && near(atBreak->elasticEnergyJoules, 1.0 / 24.0) &&
        near(failed->actuatorWorkJoules, 0.2) && near(failed->elasticEnergyJoules, 1.0 / 6.0) &&
        near(failed->actuatorWorkJoules, failed->elasticEnergyJoules + event.separationWorkJoules + event.excessReleaseJoules);
}

} // namespace

int runCrackBridgeRuptureTests() {
    const bool held = holdsUntilTheStrengthLimit();
    const bool transferred = separatesAndRedistributesAtFixedActuator();
    const bool frame = resolvesTheBridgeOpeningThroughTheFrame();
    std::printf("[crack bridge rupture] intact and dry=%d, fixed-actuator transfer and energy=%d, frame opening=%d\n",
        held, transferred, frame);
    return !(held && transferred && frame);
}

} // namespace derivean::simulation::test
