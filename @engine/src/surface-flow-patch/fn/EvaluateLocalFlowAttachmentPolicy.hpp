#pragma once

#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

inline constexpr double detachLocalFlowAltitudeMeters = 200.0;
inline constexpr double reattachLocalFlowAltitudeMeters = 160.0;
inline constexpr double detachLocalFlowHorizontalSpeedMetersPerSecond = 100.0;
inline constexpr double reattachLocalFlowHorizontalSpeedMetersPerSecond = 60.0;
inline constexpr double synchronousCatchUpThresholdSeconds = 0.25;
inline constexpr double maximumPollSynchronousTopUpSeconds = 0.10;
inline constexpr double horizontalMotionDecaySeconds = 0.12;
inline constexpr double minimumHorizontalSpeedWindowSeconds = 1.0 / 240.0;
inline constexpr double horizontalSpeedSmoothingTimeConstantSeconds = 0.10;

// Computes exact great-circle arc length [m] using the chord/haversine formula, avoiding acos(dot)
// catastrophic cancellation (~13 cm noise per high-FPS frame) during vertical motion or slow walking.
[[nodiscard]] inline double computeSphericalChordArcMeters(glm::dvec3 firstDirectionUnit,
                                                           glm::dvec3 secondDirectionUnit,
                                                           double planetRadiusMeters) noexcept {
    if (!std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double chordLength = glm::length(secondDirectionUnit - firstDirectionUnit);
    if (!std::isfinite(chordLength) || !(chordLength > 0.0)) {
        return 0.0;
    }
    return 2.0 * planetRadiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
}

// Low-pass filters horizontal ground speed [m/s] with a bounded denominator so high-FPS frames never spike.
[[nodiscard]] inline double smoothHorizontalSpeedMetersPerSecond(double previousSmoothedSpeedMetersPerSecond,
                                                                 double movedArcMeters, double deltaSeconds,
                                                                 bool hasPreviousSample) noexcept {
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 1.0e-6) || !std::isfinite(movedArcMeters) ||
        !(movedArcMeters >= 0.0)) {
        return 0.0;
    }
    const double instantaneousSpeedMetersPerSecond =
        movedArcMeters / std::max(deltaSeconds, minimumHorizontalSpeedWindowSeconds);
    if (!hasPreviousSample || !std::isfinite(previousSmoothedSpeedMetersPerSecond)) {
        return instantaneousSpeedMetersPerSecond;
    }
    const double smoothingAlpha = 1.0 - std::exp(-deltaSeconds / horizontalSpeedSmoothingTimeConstantSeconds);
    return previousSmoothedSpeedMetersPerSecond +
           smoothingAlpha * (instantaneousSpeedMetersPerSecond - previousSmoothedSpeedMetersPerSecond);
}

// Evaluates hysteresis-protected detachment of the 128 m local wave patch during high-altitude or fast flight.
// Walking on foot (flying == false) can never trigger high-speed flight detachment.
[[nodiscard]] inline bool shouldDetachLocalSurfaceFlow(bool currentlyAttached, bool flying, double altitudeMeters,
                                                       double smoothedHorizontalSpeedMetersPerSecond,
                                                       bool recentHorizontalMotion) noexcept {
    const double altitudeLimitMeters =
        currentlyAttached ? detachLocalFlowAltitudeMeters : reattachLocalFlowAltitudeMeters;
    const double speedLimitMetersPerSecond = currentlyAttached ? detachLocalFlowHorizontalSpeedMetersPerSecond
                                                               : reattachLocalFlowHorizontalSpeedMetersPerSecond;
    const bool highSpeedFlight =
        flying && recentHorizontalMotion && smoothedHorizontalSpeedMetersPerSecond > speedLimitMetersPerSecond;
    return altitudeMeters > altitudeLimitMeters || highSpeedFlight;
}

// Returns true iff a completed async prepared domain still lags behind sessionElapsedSeconds by more than
// maximumPollSynchronousTopUpSeconds and must be re-queued instead of topped up synchronously.
[[nodiscard]] inline bool preparedSurfaceFlowDomainExceedsSyncTopUpBudget(const PreparedSurfaceFlowDomain& domain,
                                                                          const WorldSurfaceFlowTileKey& primaryKey,
                                                                          double sessionElapsedSeconds) noexcept {
    const LocalSurfaceFlowPatch* referenceTile = nullptr;
    for (const auto& tile : domain.tiles) {
        if (tile.tileKey == primaryKey && tile.hasActiveMobileFlow) {
            referenceTile = &tile;
            break;
        }
        if (referenceTile == nullptr && tile.hasActiveMobileFlow) {
            referenceTile = &tile;
        }
    }
    return referenceTile != nullptr && referenceTile->hasActiveMobileFlow &&
           (sessionElapsedSeconds - referenceTile->localElapsedSeconds) > (maximumPollSynchronousTopUpSeconds + 1.0e-6);
}

} // namespace derivean::engine::surfaceFlowPatch
