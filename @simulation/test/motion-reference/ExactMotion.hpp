#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <cmath>
#include <numbers>
#include <numeric>
#include <optional>

namespace derivean::simulation::test::motionReference {
inline constexpr double massKilograms = 1e22;
inline constexpr double densityKilogramsPerCubicMeter = 4000;
inline constexpr double heatCapacityRatio = 5.0 / 3;
inline constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
inline constexpr double frequencySquaredPerSecondSquared =
    4 * std::numbers::pi * gravityConstant * densityKilogramsPerCubicMeter / 3;
inline const double initialRadiusMeters =
    std::cbrt(3 * massKilograms / (4 * std::numbers::pi * densityKilogramsPerCubicMeter));
inline const double velocityScaleMetersPerSecond = initialRadiusMeters * std::sqrt(frequencySquaredPerSecondSquared);
inline const double centralPressurePascals =
    densityKilogramsPerCubicMeter * velocityScaleMetersPerSecond * velocityScaleMetersPerSecond / 2;
inline const double bindingEnergyJoules = 0.6 * gravityConstant * massKilograms * massKilograms / initialRadiusMeters;

struct ExactMotion {
    double lengthFactor;
    double ratePerSecond;
    double pressureFactor;
};

inline std::optional<double> firstTurnSeconds(double pressureMultiplier) {
    if (pressureMultiplier == 1) {
        return std::nullopt;
    }
    return std::numbers::pi / (std::sqrt(frequencySquaredPerSecondSquared) * std::pow(2 - pressureMultiplier, 1.5));
}

// One oscillation of the exact solution derived in docs/motion-sphere.md. The material callback never sees this.
inline ExactMotion exactMotion(double pressureMultiplier, double seconds) {
    const auto turnSeconds = firstTurnSeconds(pressureMultiplier);
    if (seconds == 0 || !turnSeconds) {
        return {1, 0, 1};
    }
    const double eccentricity = pressureMultiplier - 1;
    const double inverseAxis = 2 - pressureMultiplier;
    const double phase = std::numbers::pi * seconds / *turnSeconds;
    double lowerRadians = 0;
    double upperRadians = 2 * std::numbers::pi;
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double middleRadians = std::midpoint(lowerRadians, upperRadians);
        if (middleRadians - eccentricity * std::sin(middleRadians) < phase) {
            lowerRadians = middleRadians;
        } else {
            upperRadians = middleRadians;
        }
    }
    const double anomalyRadians = std::midpoint(lowerRadians, upperRadians);
    const double denominator = 1 - eccentricity * std::cos(anomalyRadians);
    const double lengthFactor = denominator / inverseAxis;
    return {lengthFactor,
            std::sqrt(frequencySquaredPerSecondSquared * inverseAxis) * eccentricity * std::sin(anomalyRadians) /
                denominator,
            std::pow(lengthFactor, -5)};
}
} // namespace derivean::simulation::test::motionReference
