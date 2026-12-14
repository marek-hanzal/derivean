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
inline const double initialRadiusMeters =
    std::cbrt(3 * massKilograms / (4 * std::numbers::pi * densityKilogramsPerCubicMeter));
inline const double velocityScaleMetersPerSecond = initialRadiusMeters * std::sqrt(frequencySquaredPerSecondSquared);
inline const double centralPressurePascals =
    densityKilogramsPerCubicMeter * velocityScaleMetersPerSecond * velocityScaleMetersPerSecond / 2;
inline const double bindingEnergyJoules = 0.6 * gravityConstant * massKilograms * massKilograms / initialRadiusMeters;
} // namespace derivean::simulation::test::motionReference
