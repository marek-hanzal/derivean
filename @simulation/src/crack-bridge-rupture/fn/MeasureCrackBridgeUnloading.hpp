#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeUnloading.hpp"

namespace derivean::simulation::crackBridgeRupture {

// The driver end and the remaining neighbor stiffness are fixed during the instantaneous transfer.
[[nodiscard]] inline CrackBridgeUnloading measureCrackBridgeUnloading(double driverStiffnessNewtonsPerMeter,
    double neighborStiffnessNewtonsPerMeter, double bridgeForceNewtons) noexcept {
    const double openingIncrease = bridgeForceNewtons / (driverStiffnessNewtonsPerMeter + neighborStiffnessNewtonsPerMeter);
    return {openingIncrease, neighborStiffnessNewtonsPerMeter * openingIncrease,
        (0.5 * bridgeForceNewtons) * openingIncrease};
}

} // namespace derivean::simulation::crackBridgeRupture
