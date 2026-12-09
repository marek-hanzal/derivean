#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRupture.hpp"

namespace derivean::simulation::crackBridgeRupture {

// Ramp a stress-free, single-cut specimen with an intact parallel path via a compliant driver.
[[nodiscard]] std::optional<CrackBridgeRupture> evaluateCrackBridgeRupture(double driverStiffnessNewtonsPerMeter,
    double intactStiffnessNewtonsPerMeter, double bondedAreaSquareMeters, double stiffnessPerAreaNewtonsPerCubicMeter,
    double tensileStrengthPascals, double requestedEndDisplacementMeters) noexcept;

} // namespace derivean::simulation::crackBridgeRupture
