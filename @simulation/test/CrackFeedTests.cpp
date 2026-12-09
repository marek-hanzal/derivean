#include "crack-feed/fn/EvaluateCrackFeed.hpp"
#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"
#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackFeed::evaluateCrackFeed;

constexpr conductiveLayerColumn::ConductiveColumnProperties properties{
    .material = {.phase = {1000.0, 1100.0, 100000.0}, .specificHeatCapacityJoulesPerKilogramKelvin = 1000.0},
    .conductivityWattsPerMeterKelvin = 2.0,
    .densityKilogramsPerCubicMeter = 1000.0,
};
constexpr crackFeed::CrackFeedGeometry geometry{
    .apertureMeters = 0.02,
    .inletLengthMeters = 3.0,
    .slotLengthMeters = 4.0,
    .slotWallHeightMeters = 0.1,
    .wallTemperatureKelvin = 900.0,
    .pressureDropPascals = 3000.0,
    .liquidViscosityPascalSeconds = 2.0,
};
constexpr double feedKilograms = 14.0;
constexpr double liquidusEnthalpyJoulesPerKilogram = 200000.0;

[[nodiscard]] bool near(double first, double second, double tolerance = 1.0e-10) {
    return std::abs(first - second) < tolerance;
}

[[nodiscard]] bool approachesAnalyticFlowAndStopsAtFreeze() {
    const double freezeSeconds = 100.0 * std::log(2.0);
    const auto start = evaluateCrackFeed(geometry, feedKilograms, 0.0, properties);
    const auto moving = evaluateCrackFeed(geometry, feedKilograms, freezeSeconds / 2.0, properties);
    if (!start) return false;
    const auto frozen = evaluateCrackFeed(geometry, feedKilograms, start->inletFreezeSeconds, properties);
    const auto cold = evaluateCrackFeed(geometry, feedKilograms, 2.0 * freezeSeconds, properties);
    if (!moving || !frozen || !cold) return false;

    // Aperture fraction = 2 exp(-t / 100) - 1. Its cube integrates to 100 (5/6 - ln 2) s.
    // The full-opening mean velocity from planar Poiseuille flow is 1/60 m/s.
    const double expectedMeters = (100.0 / 60.0) * (5.0 / 6.0 - std::log(2.0));
    return start->reachedMeters == 0.0 && near(start->clearInletApertureMeters, 0.02) &&
        near(frozen->inletFreezeSeconds, freezeSeconds) && frozen->clearInletApertureMeters == 0.0 &&
        !std::signbit(frozen->clearInletApertureMeters) &&
        moving->reachedMeters > 0.0 && moving->reachedMeters < frozen->reachedMeters &&
        moving->clearInletApertureMeters < start->clearInletApertureMeters &&
        near(frozen->reachedMeters, expectedMeters, 0.001 * expectedMeters) &&
        near(frozen->reachedMeters, cold->reachedMeters) &&
        frozen->deliveredLiquidKilograms > 0.0 && cold->deliveredLiquidKilograms == 0.0;
}

[[nodiscard]] bool conservationAndSupplyLimits() {
    const auto moving = evaluateCrackFeed(geometry, feedKilograms, 18.0, properties);
    auto noHead = geometry;
    noHead.pressureDropPascals = 0.0;
    const auto stationary = evaluateCrackFeed(noHead, feedKilograms, 18.0, properties);
    auto shortSlot = geometry;
    shortSlot.slotLengthMeters = 0.02;
    const auto full = evaluateCrackFeed(shortSlot, feedKilograms, 18.0, properties);
    const auto spent = evaluateCrackFeed(geometry, 6.02, 18.0, properties);
    if (!moving || !stationary || !full || !spent) return false;

    constexpr double massPerMeter = 2.0;
    constexpr double driveWorkPerKilogram = 3.0;
    return near(moving->inletMassKilograms, 6.0) && moving->deliveredKilograms > 0.0 &&
        near(moving->remainingFeedKilograms + moving->inletMassKilograms + moving->deliveredKilograms, feedKilograms) &&
        near(moving->retainedEnthalpyJoules + moving->heatToWallsJoules +
            liquidusEnthalpyJoulesPerKilogram * moving->remainingFeedKilograms,
            liquidusEnthalpyJoulesPerKilogram * feedKilograms, 1.0e-8) &&
        near(moving->driveWorkJoules, moving->deliveredKilograms * driveWorkPerKilogram) &&
        near(moving->deliveredKilograms, moving->reachedMeters * massPerMeter) &&
        stationary->deliveredKilograms == 0.0 && stationary->driveWorkJoules == 0.0 &&
        near(stationary->remainingFeedKilograms, 8.0) && stationary->heatToWallsJoules > 0.0 &&
        near(full->reachedMeters, shortSlot.slotLengthMeters) && near(full->deliveredKilograms, 0.04) &&
        near(spent->deliveredKilograms, 0.02) && spent->remainingFeedKilograms == 0.0 &&
        !evaluateCrackFeed(geometry, 5.99, 18.0, properties);
}

[[nodiscard]] bool bondingFollowsDeliveryByOneCoolingTime() {
    const auto start = evaluateCrackFeed(geometry, feedKilograms, 0.0, properties);
    if (!start) return false;
    const double freezeSeconds = start->inletFreezeSeconds;
    // The outlet starts freezing within the first rate interval. Sample strictly inside it,
    // before its mean arrival time, and then much later after the entire outlet has solidified.
    const double delaySeconds = freezeSeconds / 256.0;
    const auto atClosure = evaluateCrackFeed(geometry, feedKilograms, freezeSeconds, properties);
    const auto earlyDelivery = evaluateCrackFeed(geometry, feedKilograms, delaySeconds, properties);
    const auto firstBond = evaluateCrackFeed(geometry, feedKilograms, freezeSeconds + delaySeconds, properties);
    const auto cold = evaluateCrackFeed(geometry, feedKilograms, 2.0 * freezeSeconds, properties);
    if (!atClosure || !earlyDelivery || !firstBond || !cold) return false;

    using crackBridgeTension::evaluateLocalCrackBridgeTension;
    const auto unbonded = evaluateLocalCrackBridgeTension(atClosure->bondedAreaSquareMeters, 100.0, 4.0, 0.06);
    const auto partial = evaluateLocalCrackBridgeTension(firstBond->bondedAreaSquareMeters, 100.0, 4.0, 0.06);
    const auto complete = evaluateLocalCrackBridgeTension(cold->bondedAreaSquareMeters, 100.0, 4.0, 0.06);
    if (!unbonded || !partial || !complete) return false;

    const double deliveryArea = earlyDelivery->reachedMeters * geometry.slotWallHeightMeters;
    const auto coldRupture = crackBridgeRupture::evaluateCrackBridgeRupture(100.0, 50.0,
        cold->bondedAreaSquareMeters, 100.0, 4.0, 0.1);
    const auto closedInletRupture = crackBridgeRupture::evaluateCrackBridgeRupture(100.0, 50.0,
        atClosure->bondedAreaSquareMeters, 100.0, 4.0, 0.1);
    return atClosure->bondedAreaSquareMeters == 0.0 && atClosure->deliveredKilograms > 0.0 &&
        firstBond->bondedAreaSquareMeters > 0.0 && near(firstBond->bondedAreaSquareMeters, deliveryArea) &&
        firstBond->bondedAreaSquareMeters < cold->bondedAreaSquareMeters &&
        firstBond->deliveredLiquidKilograms > 0.0 && cold->deliveredLiquidKilograms == 0.0 &&
        near(cold->bondedAreaSquareMeters, cold->reachedMeters * geometry.slotWallHeightMeters) &&
        near(firstBond->retainedEnthalpyJoules + firstBond->heatToWallsJoules +
            liquidusEnthalpyJoulesPerKilogram * firstBond->remainingFeedKilograms,
            liquidusEnthalpyJoulesPerKilogram * feedKilograms, 1.0e-8) &&
        unbonded->bridgeForceNewtons == 0.0 && near(partial->bridgeForceNewtons, 4.0 * deliveryArea) &&
        complete->bridgeForceNewtons > partial->bridgeForceNewtons &&
        near(partial->externalWorkJoules, partial->elasticEnergyJoules) &&
        closedInletRupture && !closedInletRupture->event && coldRupture && coldRupture->event &&
        near(coldRupture->event->bridgeForceBeforeNewtons, complete->bridgeForceNewtons) &&
        near(coldRupture->event->separationWorkJoules, complete->elasticEnergyJoules);
}

} // namespace

int runCrackFeedTests() {
    const bool flow = approachesAnalyticFlowAndStopsAtFreeze();
    const bool accounting = conservationAndSupplyLimits();
    const bool bonding = bondingFollowsDeliveryByOneCoolingTime();
    std::printf("[crack feed] analytic flow and freeze=%d, finite supply and ledger=%d, growing bonded area and pull=%d\n",
        flow, accounting, bonding);
    return !(flow && accounting && bonding);
}

} // namespace derivean::simulation::test
