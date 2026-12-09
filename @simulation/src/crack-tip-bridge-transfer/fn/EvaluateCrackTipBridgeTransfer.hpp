#pragma once

#include "crack-bridge-tension/schema/CrackBridgeSection.hpp"
#include "crack-tip-bridge-transfer/schema/CrackTipBridgeTransfer.hpp"
#include "edge-crack-tension/schema/TensileEdgeCrackSpecimen.hpp"

namespace derivean::simulation::crackTipBridgeTransfer {

// Carry an incoming flaw into the bridge limit, drop bridge traction, and then let the same tip respond.
[[nodiscard]] std::optional<CrackTipBridgeTransfer> evaluateCrackTipBridgeTransfer(
    const edgeCrackTension::TensileEdgeCrackSpecimen& incomingFlaw,
    const crackBridgeTension::CrackBridgeSection& bridge, double driverStiffnessNewtonsPerMeter,
    double uncrackedNeighborStiffnessNewtonsPerMeter, double referencePlacementForceNewtons,
    double requestedEndDisplacementMeters) noexcept;

} // namespace derivean::simulation::crackTipBridgeTransfer
