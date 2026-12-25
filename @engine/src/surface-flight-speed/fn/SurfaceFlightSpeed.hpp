#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

inline constexpr double minimumFlightMetersPerSecond = 4.0;
inline constexpr double maximumCruiseMetersPerSecond = 120.0;
// Clean 2-regime bounded flight envelope [4, 120] m/s (planetary-scale travel uses the orbital map/teleport).
inline constexpr double maximumFlightMetersPerSecond = 120.0;
inline constexpr double maximumVerticalFlightMetersPerSecond = 120.0;

[[nodiscard]] inline double adjustSurfaceFlightSpeed(double speedMetersPerSecond, double wheelNotches) noexcept {
    if (!std::isfinite(wheelNotches)) {
        return std::clamp(speedMetersPerSecond, minimumFlightMetersPerSecond, maximumCruiseMetersPerSecond);
    }
    // Two notches double or halve the current setting, with smooth high-resolution scrolling.
    return std::clamp(speedMetersPerSecond * std::exp2(0.5 * wheelNotches), minimumFlightMetersPerSecond,
                      maximumCruiseMetersPerSecond);
}

[[nodiscard]] inline double computeSurfaceFlightSpeed(double cruiseMetersPerSecond, double /*altitudeMeters*/,
                                                      bool accelerated) noexcept {
    const double clampedCruise =
        std::clamp(cruiseMetersPerSecond, minimumFlightMetersPerSecond, maximumCruiseMetersPerSecond);
    const double boost = accelerated ? flightAccelerationBoostMultiplier : 1.0;
    return std::min(maximumFlightMetersPerSecond, clampedCruise * boost);
}

[[nodiscard]] inline double computeSurfaceVerticalFlightSpeed(double cruiseMetersPerSecond, double /*altitudeMeters*/,
                                                              bool accelerated) noexcept {
    const double clampedCruise =
        std::clamp(cruiseMetersPerSecond, minimumFlightMetersPerSecond, maximumCruiseMetersPerSecond);
    const double boost = accelerated ? flightAccelerationBoostMultiplier : 1.0;
    return std::min(maximumVerticalFlightMetersPerSecond, clampedCruise * boost);
}

} // namespace derivean::engine::surfaceExplorer
