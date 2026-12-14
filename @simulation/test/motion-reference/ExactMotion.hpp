#pragma once
#include "motion-reference/SphereConditions.hpp"
#include <numeric>
#include <optional>
#include <stdexcept>

namespace derivean::simulation::test::motionReference {
struct ExactMotion {
    double lengthFactor;
    double ratePerSecond;
    double pressureFactor;
};

inline std::optional<double> firstTurnSeconds(double pressureMultiplier) {
    if (!(pressureMultiplier > 0 && pressureMultiplier < 2)) {
        throw std::invalid_argument("Bound sphere requires a pressure multiplier strictly between zero and two");
    }
    if (pressureMultiplier == 1) {
        return std::nullopt;
    }
    return std::numbers::pi / (std::sqrt(frequencySquaredPerSecondSquared) * std::pow(2 - pressureMultiplier, 1.5));
}

// One oscillation of the exact solution derived in docs/motion-sphere.md. The material callback never sees this.
inline ExactMotion exactMotion(double pressureMultiplier, double seconds) {
    const auto turnSeconds = firstTurnSeconds(pressureMultiplier);
    if (!std::isfinite(seconds) || seconds < 0 || (turnSeconds && seconds > 2 * *turnSeconds)) {
        throw std::invalid_argument("Sphere time outside the first oscillation");
    }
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
