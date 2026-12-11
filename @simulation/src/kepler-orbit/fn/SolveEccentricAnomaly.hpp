#pragma once

#include <cmath>
#include <limits>

namespace derivean::simulation::astronomy {

// JPL, Approximate Positions of the Planets, steps 3–4. Mean anomaly is
// reduced to [-pi, pi]. Earth and Moon both have eccentricity below 0.1.
[[nodiscard]] inline double solveEccentricAnomaly(double meanAnomalyRadians, double eccentricity) noexcept {
    double eccentricAnomaly = meanAnomalyRadians;
    for (int iteration = 0; iteration < 8; ++iteration) {
        const double residual = eccentricAnomaly - eccentricity * std::sin(eccentricAnomaly) - meanAnomalyRadians;
        if (std::abs(residual) <= 4.0 * std::numeric_limits<double>::epsilon()) {
            return eccentricAnomaly;
        }
        eccentricAnomaly -= residual / (1.0 - eccentricity * std::cos(eccentricAnomaly));
    }
    return std::numeric_limits<double>::quiet_NaN();
}

} // namespace derivean::simulation::astronomy
