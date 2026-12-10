#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

// Locomotion settings. A 100 ms frame at the maximum speed covers at most 200 m horizontally.
inline constexpr double minimumFlightMetersPerSecond = 1.0;
inline constexpr double maximumFlightMetersPerSecond = 2000.0;
inline constexpr double maximumVerticalFlightMetersPerSecond = 250.0;

[[nodiscard]] inline double adjustSurfaceFlightSpeed(double speedMetersPerSecond, double wheelNotches) noexcept {
    if (!std::isfinite(wheelNotches)) {
        return speedMetersPerSecond;
    }
    // Two notches double or halve the current setting, with smooth high-resolution scrolling.
    return std::clamp(speedMetersPerSecond * std::exp2(0.5 * wheelNotches), minimumFlightMetersPerSecond,
                      maximumFlightMetersPerSecond);
}

[[nodiscard]] inline double computeSurfaceFlightSpeed(double cruiseMetersPerSecond, double altitudeMeters,
                                                      bool accelerated) noexcept {
    const double boost = accelerated
                             ? boostedFlightMetersPerSecond / flightMetersPerSecond *
                                   std::min(maximumFlightBoostScale, 1.0 + altitudeMeters / flightBoostHeightMeters)
                             : 1.0;
    return std::min(maximumFlightMetersPerSecond, cruiseMetersPerSecond * boost);
}

} // namespace derivean::engine::surfaceExplorer
