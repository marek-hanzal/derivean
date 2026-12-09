#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeUnloading.hpp"
#include "edge-crack-tension/schema/RestrainedTensileEdgeCrackResponse.hpp"

#include <optional>

namespace derivean::simulation::crackTipBridgeTransfer {

struct CrackTipBridgeTransfer {
    enum class Status { BeforePlacement, BridgeHeld, Ruptured };

    Status status;
    double ruptureDisplacementMeters;
    double neighborForceBeforeNewtons;
    crackBridgeRupture::CrackBridgeUnloading unloading{};
    std::optional<edgeCrackTension::RestrainedTensileEdgeCrackResponse> neighborAfter;
    double elasticEnergyBeforeJoules = 0.0;
    double elasticEnergyAfterJoules = 0.0;
    double bridgeSeparationWorkJoules = 0.0;
};

} // namespace derivean::simulation::crackTipBridgeTransfer
