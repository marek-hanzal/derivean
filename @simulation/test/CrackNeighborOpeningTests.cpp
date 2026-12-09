#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"
#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackNeighborOpening::CrackNeighborOutcome;
using crackNeighborOpening::evaluateCrackNeighborOpening;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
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
    std::printf("[crack neighbor] stable and prior critical=%d, triggered cut and combined ledger=%d, equality=%d\n",
        screen, spent, boundary);
    return !(screen && spent && boundary);
}

} // namespace derivean::simulation::test
