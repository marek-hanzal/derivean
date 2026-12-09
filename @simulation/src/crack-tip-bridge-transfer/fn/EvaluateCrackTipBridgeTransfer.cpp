#include "crack-tip-bridge-transfer/fn/EvaluateCrackTipBridgeTransfer.hpp"

#include "crack-bridge-rupture/fn/MeasureCrackBridgeUnloading.hpp"
#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::crackTipBridgeTransfer {
namespace {

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

[[nodiscard]] double springEnergy(double force, double compliance) noexcept {
    return (0.5 * (force * compliance)) * force;
}

} // namespace

std::optional<CrackTipBridgeTransfer> evaluateCrackTipBridgeTransfer(
    const edgeCrackTension::TensileEdgeCrackSpecimen& incomingFlaw,
    const crackBridgeTension::CrackBridgeSection& bridge, double driverStiffnessNewtonsPerMeter,
    double uncrackedNeighborStiffnessNewtonsPerMeter, double referencePlacementForceNewtons,
    double requestedEndDisplacementMeters) noexcept {
    using Status = CrackTipBridgeTransfer::Status;
    using namespace edgeCrackTension;
    if (!positiveFinite(incomingFlaw.thicknessMeters) || !positiveFinite(incomingFlaw.toughnessPascalRootMeters) ||
        !(incomingFlaw.startingDepthFraction > 0.0) ||
        !positiveFinite(driverStiffnessNewtonsPerMeter) || !positiveFinite(uncrackedNeighborStiffnessNewtonsPerMeter) ||
        !positiveFinite(bridge.stiffnessNewtonsPerMeter) || !positiveFinite(bridge.openingLimitMeters) ||
        !positiveFinite(bridge.forceLimitNewtons) || !std::isfinite(referencePlacementForceNewtons) ||
        referencePlacementForceNewtons < 0.0 || !std::isfinite(requestedEndDisplacementMeters) ||
        requestedEndDisplacementMeters < 0.0) return std::nullopt;
    const double elasticBridgeForce = bridge.stiffnessNewtonsPerMeter * bridge.openingLimitMeters;
    constexpr double relativeRoundoff = 64.0 * std::numeric_limits<double>::epsilon();
    if (!positiveFinite(elasticBridgeForce) ||
        std::abs(elasticBridgeForce - bridge.forceLimitNewtons) > relativeRoundoff * elasticBridgeForce) return std::nullopt;

    const auto crackCompliance = measureTensileEdgeCrackComplianceMetersPerNewton(
        incomingFlaw.frontWidthMeters, incomingFlaw.planeStrainModulusPascals, incomingFlaw.startingDepthFraction);
    if (!crackCompliance) return std::nullopt;
    const double intactNeighborCompliance = 1.0 / uncrackedNeighborStiffnessNewtonsPerMeter;
    const double neighborCompliance = intactNeighborCompliance + *crackCompliance;
    const double neighborStiffness = 1.0 / neighborCompliance;
    const double driverCompliance = 1.0 / driverStiffnessNewtonsPerMeter;
    const double intactFrameCompliance = driverCompliance + intactNeighborCompliance;
    const double openFrameCompliance = driverCompliance + neighborCompliance;
    if (!positiveFinite(openFrameCompliance) || !positiveFinite(intactFrameCompliance) ||
        !positiveFinite(driverStiffnessNewtonsPerMeter + neighborStiffness)) return std::nullopt;

    // The undamaged placement sets the natural extensions. At the bridge limit its opening is prescribed.
    const double forceFromOpening = bridge.openingLimitMeters / neighborCompliance;
    const double neighborIncrement = forceFromOpening -
        referencePlacementForceNewtons * (*crackCompliance / neighborCompliance);
    const double neighborForceBefore = forceFromOpening +
        referencePlacementForceNewtons * (intactNeighborCompliance / neighborCompliance);
    const double ruptureDisplacement = bridge.openingLimitMeters +
        driverCompliance * (bridge.forceLimitNewtons + neighborIncrement);
    if (!std::isfinite(ruptureDisplacement) || !positiveFinite(neighborForceBefore)) return std::nullopt;

    CrackTipBridgeTransfer result{
        .status = Status::BridgeHeld,
        .ruptureDisplacementMeters = ruptureDisplacement,
        .neighborForceBeforeNewtons = neighborForceBefore,
        .neighborAfter = std::nullopt,
    };
    if (ruptureDisplacement < 0.0) {
        result.status = Status::BeforePlacement;
        return result;
    }
    if (ruptureDisplacement > requestedEndDisplacementMeters) return result;

    result.unloading = crackBridgeRupture::measureCrackBridgeUnloading(
        driverStiffnessNewtonsPerMeter, neighborStiffness, bridge.forceLimitNewtons);
    const double transferredForce = neighborForceBefore + result.unloading.neighborForceIncreaseNewtons;
    // Express the reloaded frame as the equivalent uncracked force at the same fixed end separation.
    const double equivalentUncrackedForce = transferredForce * (openFrameCompliance / intactFrameCompliance);
    result.neighborAfter = evaluateRestrainedTensileEdgeCrack(incomingFlaw, equivalentUncrackedForce, intactFrameCompliance);
    if (!result.neighborAfter) return std::nullopt;

    result.status = Status::Ruptured;
    result.bridgeSeparationWorkJoules = (0.5 * bridge.forceLimitNewtons) * bridge.openingLimitMeters;
    result.elasticEnergyBeforeJoules = springEnergy(neighborForceBefore + bridge.forceLimitNewtons, driverCompliance) +
        springEnergy(neighborForceBefore, neighborCompliance) + result.bridgeSeparationWorkJoules;
    result.elasticEnergyAfterJoules = springEnergy(transferredForce, openFrameCompliance) -
        result.neighborAfter->elasticEnergyReleasedJoules;
    const double accountedEnergy = result.elasticEnergyAfterJoules + result.bridgeSeparationWorkJoules +
        result.unloading.excessReleaseJoules + result.neighborAfter->fractureWorkJoules + result.neighborAfter->excessReleaseJoules;
    if (!std::isfinite(result.elasticEnergyBeforeJoules) || !std::isfinite(accountedEnergy) ||
        std::abs(result.elasticEnergyBeforeJoules - accountedEnergy) >
            relativeRoundoff * std::max(result.elasticEnergyBeforeJoules, accountedEnergy)) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::crackTipBridgeTransfer
