#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <cmath>
#include <numbers>

namespace derivean::simulation::test::motionReference {
inline constexpr double massKilograms = 1e22;
inline constexpr double densityKilogramsPerCubicMeter = 4000;
inline constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
inline constexpr double frequencySquaredPerSecondSquared =
    4 * std::numbers::pi * gravityConstant * densityKilogramsPerCubicMeter / 3;

inline double initialRadiusMeters() {
    return std::cbrt(3 * massKilograms / (4 * std::numbers::pi * densityKilogramsPerCubicMeter));
}

inline double velocityScaleMetersPerSecond() {
    return initialRadiusMeters() * std::sqrt(frequencySquaredPerSecondSquared);
}

inline double centralPressurePascals() {
    return densityKilogramsPerCubicMeter * velocityScaleMetersPerSecond() * velocityScaleMetersPerSecond() / 2;
}

inline double bindingEnergyJoules() {
    return 0.6 * gravityConstant * massKilograms * massKilograms / initialRadiusMeters();
}

} // namespace derivean::simulation::test::motionReference
