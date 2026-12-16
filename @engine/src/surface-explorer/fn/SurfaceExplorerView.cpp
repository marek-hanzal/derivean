#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept {
    return explorer.east * direction.x + explorer.up * direction.y + explorer.south * direction.z;
}

double surfaceChartYawRadians(const SurfaceExplorer& explorer) noexcept {
    if (!explorer.terrainChartYawOffsetRadians) {
        return explorer.yawRadians;
    }
    return std::remainder(explorer.yawRadians + *explorer.terrainChartYawOffsetRadians, 2.0 * std::numbers::pi);
}

SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
                                            const SurfaceRelief* relief) noexcept {
    const auto up = surfaceChartUp(explorer.chartMeters, radiusMeters);
    const auto east = surfaceChartEast(up);
    const auto south = glm::cross(east, up);
    const double yaw = surfaceChartYawRadians(explorer);
    const auto forward = east * std::sin(yaw) - south * std::cos(yaw);
    const double visualEyeOffsetMeters = computeClampedVisualEyeOffsetMeters(explorer, radiusMeters, relief);
    const double feetElevationMeters =
        hasActiveAbsoluteFlightElevation(explorer)
            ? explorer.absoluteFlightElevationMeters
            : (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters);
    return {
        projectSurfaceChart(explorer.chartMeters, radiusMeters) +
            up * (feetElevationMeters + eyeHeightMeters + visualEyeOffsetMeters),
        forward * std::cos(explorer.pitchRadians) + up * std::sin(explorer.pitchRadians),
        east * std::cos(yaw) + south * std::sin(yaw),
        up,
    };
}

void turnSurfaceExplorer(SurfaceExplorer& explorer, double yawRadians, double pitchRadians) noexcept {
    explorer.yawRadians = std::remainder(explorer.yawRadians + yawRadians, 2.0 * std::numbers::pi);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    explorer.pitchRadians = std::clamp(explorer.pitchRadians + pitchRadians, -pitchLimitRadians, pitchLimitRadians);
}

void toggleSurfaceFlight(SurfaceExplorer& explorer) noexcept {
    explorer.flying = !explorer.flying;
    explorer.grounded = false;
    explorer.radialVelocityMetersPerSecond = 0.0;
    explorer.hasAbsoluteFlightElevation = false;
    explorer.absoluteFlightElevationMeters = 0.0;
    explorer.synchronizedFlightAltitudeMeters = 0.0;
    resetSurfaceExplorerMotionState(explorer);
}

} // namespace derivean::engine::surfaceExplorer
