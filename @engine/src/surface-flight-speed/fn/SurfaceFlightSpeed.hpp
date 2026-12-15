#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

inline constexpr double minimumFlightMetersPerSecond = 1.0;
inline constexpr double maximumCruiseMetersPerSecond = 2000.0;
// Altitude-scaled high-altitude boost lets players traverse continents cleanly while keeping low flight precise.
inline constexpr double maximumFlightMetersPerSecond = 50000.0;
inline constexpr double maximumVerticalFlightMetersPerSecond = 5000.0;

[[nodiscard]] inline double adjustSurfaceFlightSpeed(double speedMetersPerSecond, double wheelNotches) noexcept {
    if (!std::isfinite(wheelNotches)) {
        return speedMetersPerSecond;
    }
    // Two notches double or halve the current setting, with smooth high-resolution scrolling.
    return std::clamp(speedMetersPerSecond * std::exp2(0.5 * wheelNotches), minimumFlightMetersPerSecond,
                      maximumCruiseMetersPerSecond);
}

[[nodiscard]] inline double computeSurfaceFlightSpeed(double cruiseMetersPerSecond, double altitudeMeters,
                                                      bool accelerated) noexcept {
    const double clampedAltitude = std::max(0.0, altitudeMeters);
    const double altitudeScale = std::min(maximumFlightBoostScale, 1.0 + clampedAltitude / flightBoostHeightMeters);
    const double boost = accelerated ? (boostedFlightMetersPerSecond / flightMetersPerSecond) * altitudeScale
                                     : std::min(16.0, 1.0 + 0.35 * clampedAltitude / flightBoostHeightMeters);
    return std::min(maximumFlightMetersPerSecond, cruiseMetersPerSecond * boost);
}

[[nodiscard]] inline double computeSurfaceVerticalFlightSpeed(double cruiseMetersPerSecond, double altitudeMeters,
                                                              bool accelerated) noexcept {
    const double clampedAltitude = std::max(0.0, altitudeMeters);
    const double altitudeScale = std::min(24.0, 1.0 + 0.5 * clampedAltitude / flightBoostHeightMeters);
    const double boost = accelerated ? (2.5 * altitudeScale) : altitudeScale;
    return std::min(maximumVerticalFlightMetersPerSecond, cruiseMetersPerSecond * boost);
}

} // namespace derivean::engine::surfaceExplorer
