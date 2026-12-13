#pragma once

#include "silicate-strength/constant/ShearStrength.hpp"

#include <algorithm>

namespace derivean::simulation::planet::silicate {

// Instantaneous shear limit for validated overburden and connected area fraction.
[[nodiscard]] constexpr double shearStrengthPascals(double pressurePascals, double connectedFraction) noexcept {
    return std::min(cohesionPascals + pressureSlope * pressurePascals, ductileLimitPascals) * connectedFraction;
}

} // namespace derivean::simulation::planet::silicate
