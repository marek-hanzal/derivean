#pragma once

#include <cmath>
#include <functional>
#include <span>

namespace derivean::simulation::thermalProfile {

// Interpolate the first crossing out of the region that meets the threshold at the surface.
template <typename Shell, typename Depth, typename Signal>
[[nodiscard]] double findSurfaceConnectedThresholdDepthMeters(std::span<const Shell> shells, double surfaceSignal,
                                                              double threshold, double radiusMeters, Depth depth,
                                                              Signal signal) noexcept {
    if (surfaceSignal < threshold) {
        return 0.0;
    }
    double outerSignal = surfaceSignal;
    double outerDepthMeters = 0.0;
    for (const auto& shell : shells) {
        const double innerSignal = std::invoke(signal, shell);
        const double innerDepthMeters = std::invoke(depth, shell);
        if (innerSignal < threshold) {
            return std::lerp(outerDepthMeters, innerDepthMeters,
                             (outerSignal - threshold) / (outerSignal - innerSignal));
        }
        outerSignal = innerSignal;
        outerDepthMeters = innerDepthMeters;
    }
    return radiusMeters;
}

} // namespace derivean::simulation::thermalProfile
