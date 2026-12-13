#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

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

void reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters) noexcept {
    if (glm::length(explorer.chartMeters) < reanchorDistanceMeters) {
        return;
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
}

} // namespace

glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept {
    return explorer.east * direction.x + explorer.up * direction.y + explorer.south * direction.z;
}

glm::dvec3 surfaceGroundDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto cell = glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    const auto center = readSurfaceVoxelCellCenterMeters(cell) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
}

double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return surfaceVoxelColumnElevationMeters(relief->reference);
    }
    return sampleSurfaceReliefElevationMeters(*relief, surfaceGroundDirection(explorer, radiusMeters));
}

void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next) noexcept {
    // At rest on the ground the feet follow the column. Airborne feet keep their
    // radial position unless the new roof overtakes them. No player time elapses.
    if (!explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0) {
        return;
    }
    const auto direction = surfaceGroundDirection(explorer, radiusMeters);
    const double rise =
        sampleSurfaceReliefElevationMeters(next, direction) - sampleSurfaceReliefElevationMeters(previous, direction);
    explorer.altitudeMeters = std::max(0.0, explorer.altitudeMeters - rise);
    if (rise > 0.0 && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond < 0.0) {
        explorer.radialVelocityMetersPerSecond = 0.0;
    }
}

SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
                                            const SurfaceRelief* relief) noexcept {
    const auto up = chartUp(explorer.chartMeters, radiusMeters);
    const auto east = chartEast(up);
    const auto south = glm::cross(east, up);
    const auto forward = east * std::sin(explorer.yawRadians) - south * std::cos(explorer.yawRadians);
    return {
        projectSurfaceChart(explorer.chartMeters, radiusMeters) +
            up * (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + eyeHeightMeters +
                  explorer.altitudeMeters),
        forward * std::cos(explorer.pitchRadians) + up * std::sin(explorer.pitchRadians),
        east * std::cos(explorer.yawRadians) + south * std::sin(explorer.yawRadians),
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
    for (double remaining = seconds; remaining > 0.0;) {
        const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
        const auto direction = (motion.forward * forward + motion.lateral * view.right) /
                               std::max(1.0, std::hypot(motion.forward, motion.lateral));
        const double speed = explorer.flying ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond,
                                                                         explorer.altitudeMeters, motion.accelerated)
                                             : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
        const double radialMotion = glm::dot(direction, view.radialUp) * speed;
        const auto tangent = (direction * speed - radialMotion * view.radialUp) /
                             (radiusMeters + groundElevation + explorer.altitudeMeters);
        const auto projectedVelocity =
            (radiusMeters * glm::dvec2{tangent.x, tangent.z} - explorer.chartMeters * tangent.y) / view.radialUp.y;
        const double timeLimit = std::min(remaining, maximumSurfaceCollisionStepSeconds);
        const double step = glm::dot(projectedVelocity, projectedVelocity) * timeLimit * timeLimit >
                                    maximumSurfaceCollisionTravelMeters * maximumSurfaceCollisionTravelMeters
                                ? maximumSurfaceCollisionTravelMeters / glm::length(projectedVelocity)
                                : timeLimit;
        remaining -= step;
        const auto feet =
            glm::dvec3{explorer.chartMeters.x, groundElevation + explorer.altitudeMeters, explorer.chartMeters.y};
        const double verticalSpeed = explorer.flying ? motion.vertical * std::min(motion.cruiseMetersPerSecond,
                                                                                  maximumVerticalFlightMetersPerSecond)
                                                     : explorer.radialVelocityMetersPerSecond;
        const auto resolved =
            collision.move(explorer, relief, radiusMeters, feet, {projectedVelocity.x, 0.0, projectedVelocity.y},
                           radialMotion, verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step);
        explorer.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
        const double support = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
        const double altitude = resolved.feetMeters.y - support;
        // Jolt's contact tolerance can leave the feet millimetres above the occupied top.
        explorer.altitudeMeters =
            resolved.verticalMetersPerSecond == 0.0 && std::abs(altitude) < surfacePlayerSkinMeters
                ? 0.0
                : std::clamp(altitude, 0.0, maximumAltitudeMeters);
        explorer.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
        motion.jump = false;
        reanchorSurfaceExplorer(explorer, radiusMeters);
    }
    reanchorSurfaceExplorer(explorer, radiusMeters);
}

} // namespace derivean::engine::surfaceExplorer
