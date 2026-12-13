#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <array>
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

// A blocked chart cut is a line in the outgoing gnomonic chart (Putman & Lin, §3.1).
// Across panels it bisects the panel normals. Within a panel it bisects the projected
// centre angles in each changing axis. At a corner both cuts can constrain motion.
[[nodiscard]] std::array<glm::dvec2, 2> chartSlideVelocities(const SurfaceExplorer& from, const SurfaceExplorer& to,
                                                             glm::dvec2 velocity) noexcept {
    const auto axes = [](glm::dvec3 up) {
        return world::frameAxes(world::dominantPanel({up.x, up.y, up.z}));
    };
    const auto axisVector = [](int axis) {
        glm::dvec3 vector{0.};
        vector[std::abs(axis) - 1] = axis > 0 ? 1. : -1.;
        return vector;
    };
    const auto slide = [&](glm::dvec3 normal) {
        const auto tangent = glm::normalize(glm::dvec2{glm::dot(normal, from.south), -glm::dot(normal, from.east)});
        return glm::dot(velocity, tangent) * tangent;
    };
    const auto first = axes(from.up);
    const auto last = axes(to.up);
    if (first != last) {
        return {slide(axisVector(first[2]) - axisVector(last[2])), glm::dvec2{0.}};
    }
    const auto along = [&](int axis) {
        const auto parallel = axisVector(axis);
        const auto projected = [&](glm::dvec3 up) {
            return glm::normalize(up - glm::dot(up, parallel) * parallel);
        };
        return slide(projected(from.up) - projected(to.up));
    };
    return {from.surfaceGridOriginCells.x != to.surfaceGridOriginCells.x ? along(first[1]) : glm::dvec2{0.},
            from.surfaceGridOriginCells.y != to.surfaceGridOriginCells.y ? along(first[0]) : glm::dvec2{0.}};
}

bool resolveSurfaceStep(const SurfaceExplorer& explorer, SurfaceExplorer& candidate, double radiusMeters,
                        const SurfaceRelief* relief, double startFeetMeters, bool jumping,
                        const SurfacePlayerCollisionResult& resolved) noexcept {
    candidate = explorer;
    candidate.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
    candidate.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
    const bool changed = reanchorSurfaceExplorer(candidate, radiusMeters, relief);
    const bool crossing = changed && hasDetailedTerrain(relief);
    double feet = resolved.feetMeters.y;
    if (crossing) {
        const double fitted = fitSurfaceFootprintMeters(candidate, radiusMeters, *relief, feet);
        if (std::abs(fitted - feet) > surfacePlayerContactToleranceMeters) {
            // The outgoing sweep may finish just short of a stair which the new lattice already
            // touches. Spend only the unused part of Jolt's grounded step at this same position.
            constexpr double limit =
                maximumWalkingStepLayers * surfaceVoxelHeightMeters + surfacePlayerContactToleranceMeters;
            if (explorer.flying || jumping || explorer.radialVelocityMetersPerSecond != 0. || !resolved.onGround ||
                fitted < feet || fitted - std::min(startFeetMeters, feet) > limit) {
                return false;
            }
            // The lift is shorter than the body, so the two overlapping cylinders cover its
            // entire vertical sweep. A ceiling in either chart must leave the raised cylinder free.
            static_assert(limit < surfacePlayerClearanceMeters);
            auto outgoing = explorer;
            outgoing.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
            if (!fitsSurfaceFootprint(outgoing, radiusMeters, *relief, fitted)) {
                return false;
            }
            feet = fitted;
        }
    }
    applySurfaceContact(candidate, radiusMeters, relief, feet, changed && !crossing);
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
        SurfaceExplorer candidate;
        SurfacePlayerCollisionResult resolved;
        const auto attempt = [&](glm::dvec2 velocity, double pitchSpeed) {
            resolved = collision.move(explorer, relief, radiusMeters, feet, {velocity.x, 0., velocity.y}, pitchSpeed,
                                      verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step);
            return resolveSurfaceStep(explorer, candidate, radiusMeters, relief, feet.y, motion.jump, resolved);
        };
        if (!attempt(projectedVelocity, radialMotion)) {
            const double speedSquared = glm::dot(projectedVelocity, projectedVelocity);
            const auto slide = [&](glm::dvec2 velocity) {
                if (speedSquared == 0. || glm::length(velocity) * step <= world::projectionRoundoff * radiusMeters) {
                    return false;
                }
                // Jolt applies pitch in proportion to travel along the original command.
                const double fraction = std::clamp(glm::dot(velocity, projectedVelocity) / speedSquared, 0., 1.);
                return attempt(velocity, radialMotion * fraction);
            };
            const auto directions = chartSlideVelocities(explorer, candidate, projectedVelocity);
            if (!slide(directions[0]) && !slide(directions[1]) && !attempt({}, 0.)) {
                // Even a vertical sweep can slide sideways into the blocked footprint.
                explorer.radialVelocityMetersPerSecond = 0.;
                motion.jump = false;
                continue;
            }
        }
        explorer = candidate;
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
