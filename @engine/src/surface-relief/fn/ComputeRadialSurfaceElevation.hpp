#pragma once

#include <cmath>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double computeRadialSurfaceElevationMeters(double volumeChangeCubicMetersPerSquareMeter,
                                                                double radiusMeters) noexcept {
    if (volumeChangeCubicMetersPerSquareMeter == 0.0) {
        return 0.0;
    }
    // Solve the spherical volume relation without subtracting two Earth-scale radii.
    const double radiusRatio = std::cbrt(1.0 + 3.0 * volumeChangeCubicMetersPerSquareMeter / radiusMeters);
    return 3.0 * volumeChangeCubicMetersPerSquareMeter / (1.0 + radiusRatio * (1.0 + radiusRatio));
}

} // namespace derivean::engine::surfaceExplorer
