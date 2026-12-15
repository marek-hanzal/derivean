// Cohesive surface explorer motion integrator (~265 lines): owns view frame derivation, chart reanchoring,
// free-air flight integration, and Jolt collision-resolved stepping on the curved planetary chart.
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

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

[[nodiscard]] double maximumReliefElevationMeters(const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    double maximumElevation = surfaceVoxelColumnElevationMeters(relief->reference);
    if (relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        maximumElevation = relief->planetaryCells->maximumTopLayer * surfaceVoxelHeightMeters;
    }
    if (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        maximumElevation = std::max(maximumElevation, relief->localFlow->maximumElevationMeters);
    }
    return maximumElevation;
}

bool reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief) noexcept {
    if (explorer.terrainChartYawOffsetRadians || hasPlanetarySurfaceRelief(relief)) {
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
    explorer.surfaceGridOriginCells += glm::uvec2(anchorCells);
    explorer.chartMeters = radiusMeters * glm::dvec2{glm::dot(positionUp, newEast), glm::dot(positionUp, newSouth)} /
                           glm::dot(positionUp, newUp);
    return true;
}

bool resolveSurfaceStep(const SurfaceExplorer& explorer, SurfaceExplorer& candidate, double radiusMeters,
                        const SurfaceRelief* relief, double startFeetMeters, bool jumping,
                        const SurfacePlayerCollisionResult& resolved) noexcept {
    candidate = explorer;
    candidate.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
    candidate.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
    const bool changed = reanchorSurfaceExplorer(candidate, radiusMeters, relief);
    const bool crossing = changed && hasPlanetarySurfaceRelief(relief);
    double feet = resolved.feetMeters.y;
    if (crossing) {
        const double fitted = fitSurfaceFootprintMeters(candidate, radiusMeters, *relief, feet);
        if (std::abs(fitted - feet) > surfacePlayerContactToleranceMeters) {
            constexpr double limit =
                maximumWalkingStepLayers * surfaceVoxelHeightMeters + surfacePlayerContactToleranceMeters;
            if (explorer.flying || jumping || explorer.radialVelocityMetersPerSecond != 0.0 || !resolved.onGround ||
                fitted < feet || fitted - std::min(startFeetMeters, feet) > limit) {
                return false;
            }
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
    return std::remainder(explorer.yawRadians + *explorer.terrainChartYawOffsetRadians, 2.0 * std::numbers::pi);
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
    if (seconds == 0.0 || (hasPlanetarySurfaceRelief(relief) && !explorer.terrainChartYawOffsetRadians)) {
        const auto previous = explorer;
        if (reanchorSurfaceExplorer(explorer, radiusMeters, relief)) {
            const double feet =
                readSurfaceExplorerGroundElevationMeters(previous, radiusMeters, relief) + previous.altitudeMeters;
            applySurfaceContact(explorer, radiusMeters, relief, feet, true);
        }
    }
    const double freeAirFloorElevationMeters = maximumReliefElevationMeters(relief) + 4.0;
    for (double remaining = seconds; remaining > 0.0;) {
        const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
        const double inputScale = std::max(1.0, std::hypot(motion.forward, motion.lateral));
        const auto direction = (motion.forward * forward + motion.lateral * view.right) / inputScale;
        const double speed = explorer.flying ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond,
                                                                         explorer.altitudeMeters, motion.accelerated)
                                             : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
        const double radialMotion =
            explorer.flying ? motion.forward * std::sin(explorer.pitchRadians) * speed / inputScale : 0.0;
        const auto tangent = (direction * speed - radialMotion * view.radialUp) /
                             (radiusMeters + groundElevation + explorer.altitudeMeters);
        const auto projectedVelocity =
            (radiusMeters * glm::dvec2{tangent.x, tangent.z} - explorer.chartMeters * tangent.y) / view.radialUp.y;
        const double verticalSpeed =
            explorer.flying
                ? motion.vertical * computeSurfaceVerticalFlightSpeed(motion.cruiseMetersPerSecond,
                                                                      explorer.altitudeMeters, motion.accelerated)
                : explorer.radialVelocityMetersPerSecond;
        const auto feet =
            glm::dvec3{explorer.chartMeters.x, groundElevation + explorer.altitudeMeters, explorer.chartMeters.y};

        // Fast exact free-air integration when flying safely above local terrain (checked at midpoint and endpoint);
        // hands seamlessly back to Jolt collision whenever approaching within 4 m of any terrain surface.
        if (explorer.flying && (feet.y > freeAirFloorElevationMeters || explorer.altitudeMeters > 6.0)) {
            const double totalVertical = verticalSpeed + radialMotion;
            const double horizontalSpeed = glm::length(projectedVelocity);
            const bool aboveAllPeaks = feet.y > freeAirFloorElevationMeters;
            double freeAirStep = remaining;
            if (horizontalSpeed > 0.0) {
                const double maximumHorizontalDistance = aboveAllPeaks
                                                             ? (0.5 * reanchorDistanceMeters)
                                                             : std::clamp(explorer.altitudeMeters * 2.0, 4.0, 2048.0);
                freeAirStep = std::min(freeAirStep, maximumHorizontalDistance / horizontalSpeed);
            }
            if (totalVertical < 0.0) {
                const double clearance = aboveAllPeaks ? (feet.y - freeAirFloorElevationMeters)
                                                       : std::max(0.0, explorer.altitudeMeters - 4.0);
                freeAirStep = std::min(freeAirStep, clearance / (-totalVertical));
            }
            if (freeAirStep > 1.0e-6) {
                const double nextFeetY = feet.y + totalVertical * freeAirStep;
                bool clearOfTerrain = aboveAllPeaks && nextFeetY >= freeAirFloorElevationMeters;
                if (!clearOfTerrain && relief != nullptr) {
                    const auto checkClear = [&](double fraction) noexcept {
                        const glm::dvec2 sampleChart =
                            explorer.chartMeters + projectedVelocity * (freeAirStep * fraction);
                        const glm::dvec3 sampleDirection = glm::normalize(surfaceDirectionToWorld(
                            explorer, {sampleChart.x / radiusMeters, 1.0, sampleChart.y / radiusMeters}));
                        const double sampleGround =
                            sampleSurfaceReliefElevationMeters(*relief, sampleDirection, radiusMeters);
                        const double sampleFeetY = feet.y + totalVertical * (freeAirStep * fraction);
                        return sampleFeetY >= sampleGround + 4.0;
                    };
                    clearOfTerrain = checkClear(0.5) && checkClear(1.0);
                } else if (!clearOfTerrain) {
                    clearOfTerrain = nextFeetY >= 4.0;
                }
                if (clearOfTerrain) {
                    remaining -= freeAirStep;
                    explorer.chartMeters += projectedVelocity * freeAirStep;
                    reanchorSurfaceExplorer(explorer, radiusMeters, relief);
                    applySurfaceContact(explorer, radiusMeters, relief, nextFeetY, false);
                    explorer.altitudeMeters = std::min(explorer.altitudeMeters, maximumAltitudeMeters);
                    motion.jump = false;
                    continue;
                }
            }
        }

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
        SurfaceExplorer candidate;
        SurfacePlayerCollisionResult resolved;
        const auto attempt = [&](glm::dvec2 velocity, double pitchSpeed) {
            resolved = collision.move(explorer, relief, radiusMeters, feet, {velocity.x, 0.0, velocity.y}, pitchSpeed,
                                      verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step);
            return resolveSurfaceStep(explorer, candidate, radiusMeters, relief, feet.y, motion.jump, resolved);
        };
        if (!attempt(projectedVelocity, radialMotion)) {
            const double speedSquared = glm::dot(projectedVelocity, projectedVelocity);
            const auto slide = [&](glm::dvec2 velocity) {
                if (speedSquared == 0.0 || glm::length(velocity) * step <= chartProjectionRoundoff * radiusMeters) {
                    return false;
                }
                const double fraction = std::clamp(glm::dot(velocity, projectedVelocity) / speedSquared, 0.0, 1.0);
                return attempt(velocity, radialMotion * fraction);
            };
            const auto directions = computeChartSlideVelocities(explorer, candidate, projectedVelocity);
            if (!slide(directions[0]) && !slide(directions[1]) && !attempt({}, 0.0)) {
                explorer.radialVelocityMetersPerSecond = 0.0;
                motion.jump = false;
                continue;
            }
        }
        explorer = candidate;
        const bool landing = !explorer.flying || (resolved.onGround && resolved.feetMeters.y < feet.y);
        explorer.altitudeMeters = landing && explorer.radialVelocityMetersPerSecond == 0.0 &&
                                          explorer.altitudeMeters < surfacePlayerSkinMeters
                                      ? 0.0
                                      : std::min(explorer.altitudeMeters, maximumAltitudeMeters);
        motion.jump = false;
    }
}

} // namespace derivean::engine::surfaceExplorer
