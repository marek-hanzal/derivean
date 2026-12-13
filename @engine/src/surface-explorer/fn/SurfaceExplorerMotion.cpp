#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

namespace {

[[nodiscard]] glm::dvec3 chartUp(glm::dvec2 position, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{position.x / radiusMeters, 1.0, position.y / radiusMeters});
}

[[nodiscard]] glm::dvec3 chartEast(glm::dvec3 up) noexcept {
    return glm::normalize(glm::dvec3{1.0, 0.0, 0.0} - up.x * up);
}

bool reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief) noexcept {
    if (explorer.terrainChartYawOffsetRadians || hasDetailedTerrain(relief)) {
        return alignTerrainChart(explorer, radiusMeters);
    }
    if (glm::length(explorer.chartMeters) < reanchorDistanceMeters) {
        return false;
    }
    const auto positionUp = chartUp(explorer.chartMeters, radiusMeters);
    const auto anchorCells = glm::ivec2(glm::round(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    const auto anchorMeters = glm::dvec2(anchorCells) / static_cast<double>(surfaceCellsPerMeter);
    const auto newUp = chartUp(anchorMeters, radiusMeters);
    const auto newEast = chartEast(newUp);
    const auto newSouth = glm::cross(newEast, newUp);
    const auto worldUp = surfaceDirectionToWorld(explorer, newUp);
    const auto worldEast = surfaceDirectionToWorld(explorer, newEast);
    explorer.south = surfaceDirectionToWorld(explorer, newSouth);
    explorer.up = worldUp;
    explorer.east = worldEast;
    // Rebase on a cell boundary and keep the player's physical position within that grid.
    explorer.surfaceGridOriginCells += glm::uvec2(anchorCells);
    explorer.chartMeters = radiusMeters * glm::dvec2{glm::dot(positionUp, newEast), glm::dot(positionUp, newSouth)} /
                           glm::dot(positionUp, newUp);
    return true;
}

bool acceptSurfaceStep(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                       const SurfacePlayerCollisionResult& resolved) noexcept {
    auto candidate = explorer;
    candidate.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
    candidate.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
    const bool changed = reanchorSurfaceExplorer(candidate, radiusMeters, relief);
    // Two tangent lattices can sample opposite sides of a sharp wall. A successful sweep in
    // the outgoing chart cannot grant a jump through a roof in the receiving chart.
    const bool crossing = changed && hasDetailedTerrain(relief);
    if (crossing && !fitsSurfaceFootprint(candidate, radiusMeters, *relief, resolved.feetMeters.y)) {
        return false;
    }
    applySurfaceContact(candidate, radiusMeters, relief, resolved.feetMeters.y, changed && !crossing);
    explorer = candidate;
    return true;
}

} // namespace

glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept {
    return explorer.east * direction.x + explorer.up * direction.y + explorer.south * direction.z;
}

double surfaceChartYawRadians(const SurfaceExplorer& explorer) noexcept {
    if (!explorer.terrainChartYawOffsetRadians) {
        return explorer.yawRadians;
    }
    return std::remainder(explorer.yawRadians + *explorer.terrainChartYawOffsetRadians, 2. * std::numbers::pi);
}

SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
                                            const SurfaceRelief* relief) noexcept {
    const auto up = chartUp(explorer.chartMeters, radiusMeters);
    const auto east = chartEast(up);
    const auto south = glm::cross(east, up);
    const double yaw = surfaceChartYawRadians(explorer);
    const auto forward = east * std::sin(yaw) - south * std::cos(yaw);
    return {
        projectSurfaceChart(explorer.chartMeters, radiusMeters) +
            up * (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + eyeHeightMeters +
                  explorer.altitudeMeters),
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
    explorer.radialVelocityMetersPerSecond = 0.0;
}

void advanceSurfaceExplorer(SurfacePlayerCollision& collision, SurfaceExplorer& explorer, SurfaceMotion motion,
                            double radiusMeters, double surfaceGravityMetersPerSecondSquared,
                            double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief) {
    if (seconds == 0. || (hasDetailedTerrain(relief) && !explorer.terrainChartYawOffsetRadians)) {
        const auto previous = explorer;
        if (reanchorSurfaceExplorer(explorer, radiusMeters, relief)) {
            const double feet =
                readSurfaceExplorerGroundElevationMeters(previous, radiusMeters, relief) + previous.altitudeMeters;
            applySurfaceContact(explorer, radiusMeters, relief, feet, true);
        }
    }
    for (double remaining = seconds; remaining > 0.0;) {
        const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
        const double inputScale = std::max(1.0, std::hypot(motion.forward, motion.lateral));
        const auto direction = (motion.forward * forward + motion.lateral * view.right) / inputScale;
        const double speed = explorer.flying ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond,
                                                                         explorer.altitudeMeters, motion.accelerated)
                                             : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
        // Level flight and strafing have exactly zero radial input, even far from the chart origin.
        const double radialMotion =
            explorer.flying ? motion.forward * std::sin(explorer.pitchRadians) * speed / inputScale : 0.0;
        const auto tangent = (direction * speed - radialMotion * view.radialUp) /
                             (radiusMeters + groundElevation + explorer.altitudeMeters);
        const auto projectedVelocity =
            (radiusMeters * glm::dvec2{tangent.x, tangent.z} - explorer.chartMeters * tangent.y) / view.radialUp.y;
        const double verticalSpeed = explorer.flying ? motion.vertical * std::min(motion.cruiseMetersPerSecond,
                                                                                  maximumVerticalFlightMetersPerSecond)
                                                     : explorer.radialVelocityMetersPerSecond;
        // A radial sweep can slide sideways at the lip of an opening. Bound both sweeps
        // together so a redirected movement cannot leave the loaded collision patch.
        const double timeLimit = std::min(remaining, maximumSurfaceCollisionStepSeconds);
        const double radialSpeedBound =
            explorer.flying ? std::abs(verticalSpeed) + std::abs(radialMotion)
                            : std::max(std::abs(verticalSpeed), motion.jump ? jumpMetersPerSecond : 0.0) +
                                  surfaceGravityMetersPerSecondSquared * timeLimit;
        const double speedBound = glm::length(projectedVelocity) + radialSpeedBound;
        const double step = speedBound * timeLimit > maximumSurfaceCollisionTravelMeters
                                ? maximumSurfaceCollisionTravelMeters / speedBound
                                : timeLimit;
        remaining -= step;
        const auto feet =
            glm::dvec3{explorer.chartMeters.x, groundElevation + explorer.altitudeMeters, explorer.chartMeters.y};
        auto resolved =
            collision.move(explorer, relief, radiusMeters, feet, {projectedVelocity.x, 0.0, projectedVelocity.y},
                           radialMotion, verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step);
        if (!acceptSurfaceStep(explorer, radiusMeters, relief, resolved)) {
            // Keep gravity, jump and vertical flight while blocked. Pitch lift needs forward travel.
            resolved = collision.move(explorer, relief, radiusMeters, feet, {}, 0., verticalSpeed, motion.jump,
                                      surfaceGravityMetersPerSecondSquared, step);
            if (!acceptSurfaceStep(explorer, radiusMeters, relief, resolved)) {
                // Even a vertical sweep can slide sideways into the blocked footprint.
                explorer.radialVelocityMetersPerSecond = 0.;
                motion.jump = false;
                continue;
            }
        }
        // Crossing a higher floor in level flight must not lose height to a contact tolerance.
        const bool landing = !explorer.flying || (resolved.onGround && resolved.feetMeters.y < feet.y);
        explorer.altitudeMeters = landing && explorer.radialVelocityMetersPerSecond == 0.0 &&
                                          explorer.altitudeMeters < surfacePlayerSkinMeters
                                      ? 0.0
                                      : std::min(explorer.altitudeMeters, maximumAltitudeMeters);
        motion.jump = false;
    }
}

} // namespace derivean::engine::surfaceExplorer
