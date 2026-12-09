#pragma once

#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::edgeCrackBending {

// Brown and Srawley pure-bending fit, Teh (2002), equation 2.39. Ascending powers of a/h.
inline constexpr std::array bendingGeometryCoefficients{1.12, -1.39, 7.32, -13.1, 14.0};

[[nodiscard]] inline double normalizedBendingStressIntensity(double depthFraction) noexcept {
    double geometryFactor = 0.0;
    for (auto coefficient = bendingGeometryCoefficients.rbegin(); coefficient != bendingGeometryCoefficients.rend(); ++coefficient) {
        geometryFactor = geometryFactor * depthFraction + *coefficient;
    }
    return geometryFactor * std::sqrt(depthFraction);
}

[[nodiscard]] inline double bendingStressIntensityPascalRootMeters(
    double tensileStressPascals, double thicknessMeters, double depthFraction) noexcept {
    return tensileStressPascals * std::sqrt(std::numbers::pi * thicknessMeters) * normalizedBendingStressIntensity(depthFraction);
}

} // namespace derivean::simulation::edgeCrackBending
