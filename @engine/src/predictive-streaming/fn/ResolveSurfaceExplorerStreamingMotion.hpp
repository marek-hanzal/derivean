#pragma once

#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::predictiveStreaming {

// Extracts chart-space velocity (east, elevation, south) and camera forward unit vector from SurfaceExplorer.
[[nodiscard]] inline PredictiveStreamingMotion resolveSurfaceExplorerStreamingMotion(
    const surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    const double flightVelocitySquared = glm::dot(explorer.lastObservedFlightVelocityMetersPerSecond,
                                                  explorer.lastObservedFlightVelocityMetersPerSecond);
    const bool useObservedFlightVelocity =
        explorer.flying && std::isfinite(flightVelocitySquared) && flightVelocitySquared > 0.0;
    const glm::dvec2 horizontalVelocity = useObservedFlightVelocity ? explorer.lastObservedFlightVelocityMetersPerSecond
                                                                    : explorer.horizontalVelocityMetersPerSecond;
    const double yawRadians = surfaceExplorer::surfaceChartYawRadians(explorer);
    const double pitchRadians = std::isfinite(explorer.pitchRadians) ? explorer.pitchRadians : 0.0;
    const double cosinePitch = std::cos(pitchRadians);
    const glm::dvec3 forwardDirection{
        std::sin(yawRadians) * cosinePitch,
        std::sin(pitchRadians),
        -std::cos(yawRadians) * cosinePitch,
    };
    const bool finiteForward =
        std::isfinite(forwardDirection.x) && std::isfinite(forwardDirection.y) && std::isfinite(forwardDirection.z);
    return PredictiveStreamingMotion{
        .velocityMetersPerSecond =
            {
                std::isfinite(horizontalVelocity.x) ? horizontalVelocity.x : 0.0,
                std::isfinite(explorer.radialVelocityMetersPerSecond) ? explorer.radialVelocityMetersPerSecond : 0.0,
                std::isfinite(horizontalVelocity.y) ? horizontalVelocity.y : 0.0,
            },
        .forwardDirectionUnit = finiteForward ? forwardDirection : glm::dvec3{0.0, 0.0, -1.0},
        .hasForwardDirection = finiteForward,
    };
}

} // namespace derivean::engine::predictiveStreaming
