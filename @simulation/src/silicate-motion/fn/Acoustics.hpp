#pragma once
#include "silicate-motion/schema/InterfaceState.hpp"

namespace derivean::simulation::motion {

// Match both outgoing characteristics. See Ketcheson, LeVeque & del Razo in credits.md.
inline InterfaceState acousticContact(double leftPressure, double leftSpeed, double leftImpedance, double rightPressure,
                                      double rightSpeed, double rightImpedance) noexcept {
    const double sum = leftImpedance + rightImpedance;
    return {(leftImpedance * leftSpeed + rightImpedance * rightSpeed + leftPressure - rightPressure) / sum,
            (rightImpedance * leftPressure + leftImpedance * rightPressure +
             leftImpedance * rightImpedance * (leftSpeed - rightSpeed)) /
                sum};
}
} // namespace derivean::simulation::motion
