#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRuptureEvent.hpp"
#include "crack-neighbor-opening/schema/CrackNeighborPreload.hpp"
#include "crack-neighbor-opening/schema/PrestressedCrackNeighborOpening.hpp"

#include <optional>

namespace derivean::simulation::crackNeighborOpening {

// The driver and neighbor share the placement force while the newly solid bridge starts unloaded.
[[nodiscard]] std::optional<PrestressedCrackNeighborOpening> evaluatePrestressedCrackNeighborOpening(
    const crackBridgeRupture::CrackBridgeRuptureEvent& rupture, double driverStiffnessNewtonsPerMeter,
    double bridgeStiffnessNewtonsPerMeter, const CrackNeighborPreload& preload) noexcept;

} // namespace derivean::simulation::crackNeighborOpening
