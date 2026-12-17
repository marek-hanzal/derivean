// Cohesive surface explorer motion integrator (~255 lines): owns chart reanchoring, free-air absolute-elevation
// flight stepping, Jolt collision substeps with tangent sliding, and grounded walking feel updates.
// Cohesive surface explorer motion integrator (~259 lines): owns horizontal/vertical walking, jumping, free-air
// flight stepping, chart reanchoring, and Jolt collision fallback resolution.
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

bool reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief) noexcept {
    if (explorer.terrainChartYawOffsetRadians || hasPlanetarySurfaceRelief(relief)) {
        return alignTerrainChart(explorer, radiusMeters);
    }
    if (glm::length(explorer.chartMeters) < reanchorDistanceMeters) {
        return false;
    }
    const auto positionUp = surfaceChartUp(explorer.chartMeters, radiusMeters);
    const auto anchorCells = glm::ivec2(glm::round(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    const auto anchorMeters = glm::dvec2(anchorCells) / static_cast<double>(surfaceCellsPerMeter);
    const auto newUp = surfaceChartUp(anchorMeters, radiusMeters);
    const auto newEast = surfaceChartEast(newUp);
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
                        glm::dvec2 horizontalVelocityMetersPerSecond,
                        const SurfacePlayerCollisionResult& resolved) noexcept {
    candidate = explorer;
    candidate.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
    candidate.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
    candidate.horizontalVelocityMetersPerSecond =
        explorer.flying ? glm::dvec2{0.0, 0.0} : horizontalVelocityMetersPerSecond;
    const bool changed = reanchorSurfaceExplorer(candidate, radiusMeters, relief);
    if (changed && !explorer.flying) {
        rotateSurfaceExplorerHorizontalVelocity(explorer, candidate);
    }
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

void absorbBlockedHorizontalMomentum(SurfaceExplorer& explorer, glm::dvec2 previousChartMeters,
                                     double stepSeconds) noexcept {
    const glm::dvec2 achievedVelocity = (explorer.chartMeters - previousChartMeters) / stepSeconds;
    const double activeSpeed = glm::length(explorer.horizontalVelocityMetersPerSecond);
    if (activeSpeed <= 1.0e-4) {
        return;
    }
    const double forwardAchieved = glm::dot(achievedVelocity, explorer.horizontalVelocityMetersPerSecond) / activeSpeed;
    if (forwardAchieved < 0.5 * activeSpeed) {
        const double achievedSpeed = glm::length(achievedVelocity);
        explorer.horizontalVelocityMetersPerSecond =
            achievedSpeed > activeSpeed ? achievedVelocity * (activeSpeed / achievedSpeed) : achievedVelocity;
    }
}

} // namespace

void advanceSurfaceExplorer(SurfacePlayerCollision& collision, SurfaceExplorer& explorer, SurfaceMotion motion,
                            double radiusMeters, double surfaceGravityMetersPerSecondSquared,
                            double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief) {
    if (!explorer.flying) {
        explorer.hasAbsoluteFlightElevation = false;
    }
    if (seconds == 0.0 || (hasPlanetarySurfaceRelief(relief) && !explorer.terrainChartYawOffsetRadians)) {
        const auto previous = explorer;
        if (reanchorSurfaceExplorer(explorer, radiusMeters, relief)) {
            if (!explorer.flying) {
                rotateSurfaceExplorerHorizontalVelocity(previous, explorer);
            }
            const double feet = hasActiveAbsoluteFlightElevation(previous)
                                    ? previous.absoluteFlightElevationMeters
                                    : (readSurfaceExplorerGroundElevationMeters(previous, radiusMeters, relief) +
                                       previous.altitudeMeters);
            applySurfaceContact(explorer, radiusMeters, relief, feet, true);
        } else if (explorer.flying && !hasActiveAbsoluteFlightElevation(explorer)) {
            const double feet =
                readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters;
            synchronizeFlightElevationState(explorer, feet, maximumAltitudeMeters);
        }
    }
    const double freeAirFloorElevationMeters = maximumReliefElevationMeters(relief) + 4.0;
    for (double remaining = seconds; remaining > 0.0;) {
        const double feetElevationMeters =
            hasActiveAbsoluteFlightElevation(explorer)
                ? explorer.absoluteFlightElevationMeters
                : (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters);
        if (explorer.flying && !hasActiveAbsoluteFlightElevation(explorer)) {
            synchronizeFlightElevationState(explorer, feetElevationMeters, maximumAltitudeMeters);
        }
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
        const double inputScale = std::max(1.0, std::hypot(motion.forward, motion.lateral));
        const auto direction = (motion.forward * forward + motion.lateral * view.right) / inputScale;
        const double speed = explorer.flying ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond,
                                                                         explorer.altitudeMeters, motion.accelerated)
                                             : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
        const double radialMotion =
            explorer.flying ? motion.forward * std::sin(explorer.pitchRadians) * speed / inputScale : 0.0;
        const auto tangent = (direction * speed - radialMotion * view.radialUp) / (radiusMeters + feetElevationMeters);
        const auto projectedVelocity =
            (radiusMeters * glm::dvec2{tangent.x, tangent.z} - explorer.chartMeters * tangent.y) / view.radialUp.y;
        const double verticalSpeed =
            explorer.flying
                ? motion.vertical * computeSurfaceVerticalFlightSpeed(motion.cruiseMetersPerSecond,
                                                                      explorer.altitudeMeters, motion.accelerated)
                : explorer.radialVelocityMetersPerSecond;
        const auto feet = glm::dvec3{explorer.chartMeters.x, feetElevationMeters, explorer.chartMeters.y};

        if (const auto freeAirStep =
                computeFreeAirFlightStepSeconds(explorer, relief, radiusMeters, feet.y, freeAirFloorElevationMeters,
                                                projectedVelocity, verticalSpeed + radialMotion, remaining)) {
            remaining -= *freeAirStep;
            const double targetFeetElevationMeters = feet.y + (verticalSpeed + radialMotion) * (*freeAirStep);
            const bool highSpeedFlight =
                explorer.hasAbsoluteFlightElevation &&
                glm::length(projectedVelocity) > highSpeedFlightNonBlockingSpeedMetersPerSecond;
            explorer.chartMeters += projectedVelocity * (*freeAirStep);
            reanchorSurfaceExplorer(explorer, radiusMeters, relief);
            applySurfaceContact(explorer, radiusMeters, relief, targetFeetElevationMeters, false, highSpeedFlight);
            synchronizeFlightElevationState(explorer, explorer.absoluteFlightElevationMeters, maximumAltitudeMeters);
            explorer.grounded = false;
            resetSurfaceExplorerMotionState(explorer);
            explorer.lastObservedFlightVelocityMetersPerSecond = projectedVelocity;
            motion.jump = false;
            continue;
        }

        const double timeLimit = std::min(remaining, maximumSurfaceCollisionStepSeconds);
        const double radialSpeedBound =
            explorer.flying ? std::abs(verticalSpeed) + std::abs(radialMotion)
                            : std::max(std::abs(verticalSpeed), motion.jump ? jumpMetersPerSecond : 0.0) +
                                  surfaceGravityMetersPerSecondSquared * timeLimit;
        const double horizontalSpeedBound =
            explorer.flying
                ? glm::length(projectedVelocity)
                : std::max(glm::length(projectedVelocity), glm::length(explorer.horizontalVelocityMetersPerSecond));
        const double speedBound = horizontalSpeedBound + radialSpeedBound;
        const double step = speedBound * timeLimit > maximumSurfaceCollisionTravelMeters
                                ? maximumSurfaceCollisionTravelMeters / speedBound
                                : timeLimit;
        remaining -= step;
        constexpr double maximumGroundedAltitudeMeters =
            maximumWalkingStepLayers * surfaceVoxelHeightMeters + surfacePlayerSkinMeters;
        const bool treatedAsGrounded = explorer.grounded && explorer.altitudeMeters <= maximumGroundedAltitudeMeters &&
                                       explorer.radialVelocityMetersPerSecond <= 0.0;
        const glm::dvec2 horizontalVelocity =
            explorer.flying ? projectedVelocity
                            : updateSurfaceExplorerHorizontalVelocity(explorer.horizontalVelocityMetersPerSecond,
                                                                      projectedVelocity, treatedAsGrounded, step);
        SurfaceExplorer candidate;
        SurfacePlayerCollisionResult resolved;
        const auto attempt = [&](glm::dvec2 velocity, double pitchSpeed) {
            resolved = collision.move(explorer, relief, radiusMeters, feet, {velocity.x, 0.0, velocity.y}, pitchSpeed,
                                      verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step);
            return resolveSurfaceStep(explorer, candidate, radiusMeters, relief, feet.y, motion.jump, velocity,
                                      resolved);
        };
        if (!attempt(horizontalVelocity, radialMotion)) {
            const double speedSquared = glm::dot(horizontalVelocity, horizontalVelocity);
            const auto slide = [&](glm::dvec2 velocity) {
                if (speedSquared == 0.0 || glm::length(velocity) * step <= chartProjectionRoundoff * radiusMeters) {
                    return false;
                }
                const double fraction = std::clamp(glm::dot(velocity, horizontalVelocity) / speedSquared, 0.0, 1.0);
                return attempt(velocity, radialMotion * fraction);
            };
            const auto directions = computeChartSlideVelocities(explorer, candidate, horizontalVelocity);
            if (!slide(directions[0]) && !slide(directions[1]) && !attempt({}, 0.0)) {
                explorer.radialVelocityMetersPerSecond = 0.0;
                explorer.horizontalVelocityMetersPerSecond = {0.0, 0.0};
                motion.jump = false;
                continue;
            }
        }
        const bool chartChanged =
            candidate.surfaceGridOriginCells != explorer.surfaceGridOriginCells || candidate.up != explorer.up;
        const glm::dvec2 previousChartMeters = explorer.chartMeters;
        explorer = candidate;
        const bool landing = !explorer.flying || (resolved.onGround && resolved.feetMeters.y < feet.y);
        const double preClampAltitudeMeters = explorer.altitudeMeters;
        explorer.altitudeMeters = landing && explorer.radialVelocityMetersPerSecond == 0.0 &&
                                          explorer.altitudeMeters < surfacePlayerSkinMeters
                                      ? 0.0
                                      : std::min(explorer.altitudeMeters, maximumAltitudeMeters);
        explorer.grounded = !explorer.flying && resolved.onGround;
        if (explorer.flying) {
            if (explorer.hasAbsoluteFlightElevation) {
                explorer.absoluteFlightElevationMeters -= (preClampAltitudeMeters - explorer.altitudeMeters);
                explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
            }
            resetSurfaceExplorerMotionState(explorer);
            explorer.lastObservedFlightVelocityMetersPerSecond = projectedVelocity;
        } else {
            explorer.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};
            const double newFeetElevationMeters =
                readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters;
            const double stepDeltaMeters = newFeetElevationMeters - feet.y;
            const bool steppedVertically = resolved.startedOnGround && resolved.onGround &&
                                           std::abs(stepDeltaMeters) >= minimumStepSmoothingDeltaMeters;
            if (!chartChanged && !steppedVertically && step > 1.0e-5) {
                absorbBlockedHorizontalMomentum(explorer, previousChartMeters, step);
            }
            updateSurfaceExplorerVerticalFeel(explorer, radiusMeters, relief, resolved.startedOnGround,
                                              resolved.onGround, motion.jump, stepDeltaMeters,
                                              resolved.impactSpeedMetersPerSecond, step);
        }
        motion.jump = false;
    }
}

} // namespace derivean::engine::surfaceExplorer
