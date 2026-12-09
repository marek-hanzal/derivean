#include "crack-tip-bridge-transfer/fn/EvaluateCrackTipBridgeTransfer.hpp"
#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackTipBridgeTransfer::evaluateCrackTipBridgeTransfer;
using Status = crackTipBridgeTransfer::CrackTipBridgeTransfer::Status;
using TipStatus = edgeCrackTension::RestrainedTensileEdgeCrackResponse::Status;

constexpr crackBridgeTension::CrackBridgeSection bridge{1.0e6, 1.0, 1.0e-6};
constexpr edgeCrackTension::TensileEdgeCrackSpecimen shallowFlaw{1.0, 2.0, 0.3, 1.0e6, 1.95};
constexpr edgeCrackTension::TensileEdgeCrackSpecimen cappedFlaw{
    1.0, 2.0, edgeCrackTension::maximumCalibratedCrackDepthFraction, 1.0e6, 1.0};
constexpr double driverStiffness = 1.0e6;
constexpr double neighborStiffness = 2.0e6;
constexpr double placementForce = 1.0;
constexpr double proofDisplacement = 4.0e-6;

[[nodiscard]] bool near(double actual, double expected, double tolerance = 1.0e-12) {
    return std::abs(actual - expected) < tolerance;
}

[[nodiscard]] bool carriesDepthAndBalancesBothReleases() {
    const auto shallow = evaluateCrackTipBridgeTransfer(
        shallowFlaw, bridge, driverStiffness, neighborStiffness, placementForce, proofDisplacement);
    const auto capped = evaluateCrackTipBridgeTransfer(
        cappedFlaw, bridge, driverStiffness, neighborStiffness, placementForce, proofDisplacement);
    if (!shallow || !shallow->neighborAfter || !capped || !capped->neighborAfter) return false;
    const auto& growing = *shallow->neighborAfter;
    const auto& carried = *capped->neighborAfter;
    const auto balance = [](const auto& event) {
        return near(event.elasticEnergyBeforeJoules,
            event.elasticEnergyAfterJoules + event.bridgeSeparationWorkJoules + event.unloading.excessReleaseJoules +
                event.neighborAfter->fractureWorkJoules + event.neighborAfter->excessReleaseJoules, 1.0e-18);
    };

    // Independent integration of the geometry polynomial gives C_extra = 0.2797446849 / 3.5394796941 µm/N.
    // Use those compliances in the two force balances at the bridge limit and after it unloads.
    return shallow->status == Status::Ruptured && capped->status == Status::Ruptured &&
        near(shallow->ruptureDisplacementMeters, 2.923706604192204e-6, 1.0e-18) &&
        near(capped->ruptureDisplacementMeters, 1.371334952415521e-6, 1.0e-18) &&
        near(shallow->unloading.neighborForceIncreaseNewtons, 0.561878346069928) &&
        near(capped->unloading.neighborForceIncreaseNewtons, 0.198433183720638) &&
        near(capped->unloading.openingIncreaseMeters, 8.015668162793616e-7, 1.0e-18) &&
        near(growing.initialOpeningForceNewtons, 2.485584950262132) &&
        growing.initialDepthMeters == 0.3 && growing.finalDepthFraction == cappedFlaw.startingDepthFraction &&
        growing.fractureWorkJoules > 0.0 && growing.excessReleaseJoules > 0.0 &&
        carried.initialDepthMeters == cappedFlaw.startingDepthFraction && carried.status == TipStatus::FitLimit &&
        carried.finalDepthMeters == carried.initialDepthMeters && carried.fractureWorkJoules == 0.0 &&
        near(capped->bridgeSeparationWorkJoules, 5.0e-7, 1.0e-18) &&
        near(capped->elasticEnergyAfterJoules, 8.179975820301998e-7, 1.0e-18) &&
        balance(*shallow) && balance(*capped);
}

[[nodiscard]] bool respectsTheActualRuptureLimit() {
    const auto held = evaluateCrackTipBridgeTransfer(
        shallowFlaw, bridge, driverStiffness, neighborStiffness, placementForce, 1.5e-6);
    const auto earlier = evaluateCrackTipBridgeTransfer(
        cappedFlaw, bridge, driverStiffness, neighborStiffness, placementForce, 1.5e-6);
    const auto beforePlacement = evaluateCrackTipBridgeTransfer(
        cappedFlaw, bridge, driverStiffness, neighborStiffness, 10.0, proofDisplacement);
    if (!held || !earlier || !beforePlacement) return false;
    const auto atLimit = evaluateCrackTipBridgeTransfer(
        shallowFlaw, bridge, driverStiffness, neighborStiffness, placementForce, held->ruptureDisplacementMeters);
    return held->status == Status::BridgeHeld && !held->neighborAfter &&
        earlier->status == Status::Ruptured && earlier->neighborAfter &&
        atLimit && atLimit->status == Status::Ruptured && atLimit->neighborAfter &&
        beforePlacement->status == Status::BeforePlacement && !beforePlacement->neighborAfter;
}

} // namespace

int runCrackTipBridgeTransferTests() {
    const bool transfer = carriesDepthAndBalancesBothReleases();
    const bool timing = respectsTheActualRuptureLimit();
    std::printf("[crack tip bridge transfer] carried depth and balance=%d, rupture limit=%d\n", transfer, timing);
    return !(transfer && timing);
}

} // namespace derivean::simulation::test
