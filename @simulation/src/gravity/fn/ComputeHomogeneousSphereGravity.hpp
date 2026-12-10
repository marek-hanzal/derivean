#pragma once

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <numbers>

namespace derivean::simulation::gravity {

[[nodiscard]] constexpr double computeHomogeneousSphereGravityMetersPerSecondSquared(
    double radiusMeters, double densityKilogramsPerCubicMeter) noexcept {
    return (4.0 * std::numbers::pi / 3.0) * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
           densityKilogramsPerCubicMeter * radiusMeters;
}

} // namespace derivean::simulation::gravity
