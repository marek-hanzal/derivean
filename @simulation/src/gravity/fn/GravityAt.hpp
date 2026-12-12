#pragma once

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

namespace derivean::simulation::gravity {

[[nodiscard]] inline double gravityAt(double radiusMeters, double enclosedMassKilograms) noexcept {
    return newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * enclosedMassKilograms /
           (radiusMeters * radiusMeters);
}

} // namespace derivean::simulation::gravity
