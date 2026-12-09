#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"
#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"
#include "crack-neighbor-opening/fn/EvaluatePrestressedCrackNeighborOpening.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackNeighborOpening::CrackNeighborOutcome;
using crackNeighborOpening::evaluateCrackNeighborOpening;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
}

[[nodiscard]] bool prestressAndInitiation(
    const crackBridgeRupture::CrackBridgeRuptureEvent& rupture) {
    using crackNeighborOpening::CrackNeighborPreload;
    using crackNeighborOpening::evaluatePrestressedCrackNeighborOpening;
    CrackNeighborPreload preload{
        .stiffnessNewtonsPerMeter = 50.0,
        .placementForceNewtons = 2.0,
        .freePeakTensionPascals = 1.0,
        .tensileLimitPascals = 8.0,
        .cutAreaSquareMeters = 0.5,
        .singleFaceEnergyJoulesPerSquareMeter = 0.05,
    };
    const auto triggered = evaluatePrestressedCrackNeighborOpening(rupture, 100.0, 100.0, preload);
    preload.tensileLimitPascals = 9.0;
    const auto belowTension = evaluatePrestressedCrackNeighborOpening(rupture, 100.0, 100.0, preload);
    preload.tensileLimitPascals = 7.0;
    const auto prior = evaluatePrestressedCrackNeighborOpening(rupture, 100.0, 100.0, preload);
    preload.tensileLimitPascals = 8.0;
    preload.singleFaceEnergyJoulesPerSquareMeter = 1.0;
    const auto belowEnergy = evaluatePrestressedCrackNeighborOpening(rupture, 100.0, 100.0, preload);
    if (!triggered || !belowTension || !prior || !belowEnergy) return false;

    // Absolute forces just before rupture are 5, 3 and 2 N in the driver, neighbor and bridge.
    // With only the neighbor cut, the constrained driver and bridge each retain 3.5 N.
    // With only the bridge cut, the driver and neighbor each hold 11/3 N.
    constexpr double energyBefore = 25.0 / 200.0 + 9.0 / 100.0 + 4.0 / 200.0;
    constexpr double neighborRemoved = 2.0 * 12.25 / 200.0;
    constexpr double bridgeRemoved = (121.0 / 9.0) * (1.0 / 200.0 + 1.0 / 100.0);
    const auto& opening = triggered->opening;
    return near(triggered->placementForceNewtons, 2.0) && near(triggered->axialForceBeforeNewtons, 3.0) &&
        near(triggered->frameComplianceBeforeMetersPerNewton, 0.025) &&
        near(triggered->frameComplianceAfterMetersPerNewton, 0.03) &&
        near(triggered->axialForceAfterNewtons, 11.0 / 3.0) && near(triggered->peakTensionBeforePascals, 7.0) &&
        near(triggered->peakTensionIncreasePascals, 4.0 / 3.0) &&
        near(opening.availableBeforeJoules, energyBefore - neighborRemoved) &&
        near(opening.availableAfterJoules, bridgeRemoved) && near(opening.separationWorkJoules, 0.05) &&
        opening.outcome == CrackNeighborOutcome::OpenedAtBridgeRupture &&
        near(energyBefore, rupture.separationWorkJoules + rupture.excessReleaseJoules +
            opening.separationWorkJoules + opening.excessReleaseJoules) &&
        belowTension->opening.outcome == CrackNeighborOutcome::Held && belowTension->opening.separationWorkJoules == 0.0 &&
        prior->opening.outcome == CrackNeighborOutcome::AlreadyCritical && prior->opening.separationWorkJoules == 0.0 &&
        belowEnergy->opening.outcome == CrackNeighborOutcome::Held && belowEnergy->opening.separationWorkJoules == 0.0;
}

} // namespace

int runCrackNeighborOpeningTests() {
    // At 50 mm actuator displacement the driver, intact path and bridge have 0.075 J stored.
    // Removing only the neighbor leaves 0.0625 J. Removing only the bridge leaves 1/24 J.
    const auto trial = crackBridgeRupture::evaluateCrackBridgeRupture(100.0, 50.0, 0.5, 200.0, 4.0, 0.05);
    if (!trial || !trial->event) return 1;
    const auto& rupture = *trial->event;

    const auto held = evaluateCrackNeighborOpening(rupture, 100.0, 100.0, 0.03, 1.0);
    const auto triggered = evaluateCrackNeighborOpening(rupture, 100.0, 100.0, 0.01, 1.0);
    const auto earlier = evaluateCrackNeighborOpening(rupture, 100.0, 100.0, 0.005, 1.0);
    if (!held || !triggered || !earlier) return 1;

    const bool screen = held->outcome == CrackNeighborOutcome::Held &&
        near(held->availableBeforeJoules, 0.075 - 0.0625) && near(held->availableAfterJoules, 1.0 / 24.0) &&
        near(held->maximumLigamentAreaSquareMeters, 1.0 / 48.0) && near(held->separationCostJoules, 0.06) &&
        held->separationWorkJoules == 0.0 && held->excessReleaseJoules == 0.0 &&
        earlier->outcome == CrackNeighborOutcome::AlreadyCritical &&
        earlier->separationWorkJoules == 0.0 && earlier->excessReleaseJoules == 0.0;
    const bool spent = triggered->outcome == CrackNeighborOutcome::OpenedAtBridgeRupture &&
        near(triggered->separationWorkJoules, 0.02) && near(triggered->excessReleaseJoules, 1.0 / 24.0 - 0.02) &&
        near(trial->actuatorWorkJoules, rupture.separationWorkJoules + rupture.excessReleaseJoules +
            triggered->separationWorkJoules + triggered->excessReleaseJoules) &&
        !evaluateCrackNeighborOpening(rupture, 100.0, 100.0, 0.0, 1.0);
    const auto exactCost = evaluateCrackNeighborOpening(rupture, 100.0, 100.0, held->maximumLigamentAreaSquareMeters, 1.0);
    const auto aboveLimit = evaluateCrackNeighborOpening(rupture, 100.0, 100.0,
        std::nextafter(held->maximumLigamentAreaSquareMeters, 1.0), 1.0);
    const bool boundary = exactCost && exactCost->outcome == CrackNeighborOutcome::OpenedAtBridgeRupture &&
        exactCost->excessReleaseJoules == 0.0 && aboveLimit && aboveLimit->outcome == CrackNeighborOutcome::Held;
    const bool preload = prestressAndInitiation(rupture);
    std::printf("[crack neighbor] stable and prior critical=%d, triggered cut and combined ledger=%d, equality=%d, cooling load=%d\n",
        screen, spent, boundary, preload);
    return !(screen && spent && boundary && preload);
}

} // namespace derivean::simulation::test
