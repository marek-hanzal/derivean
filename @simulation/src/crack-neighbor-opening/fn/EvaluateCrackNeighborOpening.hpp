#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRuptureEvent.hpp"
#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"

#include <optional>

namespace derivean::simulation::crackNeighborOpening {

// Screen a single transverse ligament at the primary rupture displacement, with the actuator held fixed.
[[nodiscard]] std::optional<CrackNeighborOpening> evaluateCrackNeighborOpening(
    const crackBridgeRupture::CrackBridgeRuptureEvent& bridgeRupture, double driverStiffnessNewtonsPerMeter,
    double bridgeStiffnessNewtonsPerMeter, double ligamentAreaSquareMeters,
    double singleFaceEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::crackNeighborOpening
