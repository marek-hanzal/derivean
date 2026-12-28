#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ResolveVolumetricWalkResumeEscape.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/RefreshVolumetricTerrainCollisionBody.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

void applyVolumetricSurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                                   double feetElevationMeters) noexcept {
    const double supportElevationMeters =
        relief != nullptr ? readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) : 0.0;
    explorer.insideSurfaceGap = feetElevationMeters < supportElevationMeters - surfacePlayerContactToleranceMeters;
    explorer.altitudeMeters = feetElevationMeters - supportElevationMeters;
    explorer.hasAbsoluteFlightElevation = false;
    explorer.absoluteFlightElevationMeters = 0.0;
    explorer.synchronizedFlightAltitudeMeters = 0.0;
}

bool resolveSurfaceStep(const SurfaceExplorer& explorer, SurfaceExplorer& candidate, double radiusMeters,
                        const SurfaceRelief* relief, double startFeetMeters, bool jumping,
                        glm::dvec2 horizontalVelocityMetersPerSecond, const SurfacePlayerCollisionResult& resolved,
                        bool volumetricCollisionActive) noexcept {
    candidate = explorer;
    candidate.chartMeters = {resolved.feetMeters.x, resolved.feetMeters.z};
    candidate.radialVelocityMetersPerSecond = resolved.verticalMetersPerSecond;
    candidate.horizontalVelocityMetersPerSecond = horizontalVelocityMetersPerSecond;
    const bool changed = reanchorSurfaceExplorer(candidate, radiusMeters, relief);
    if (changed) {
        rotateSurfaceExplorerHorizontalVelocity(explorer, candidate);
    }
    const bool crossing = !volumetricCollisionActive && changed && hasPlanetarySurfaceRelief(relief);
    double feet = resolved.feetMeters.y;
    if (crossing) {
        const double fitted = fitSurfaceFootprintMeters(candidate, radiusMeters, *relief, feet);
        if (std::abs(fitted - feet) > surfacePlayerContactToleranceMeters) {
            constexpr double limit = maximumWalkingStepHeightMeters + surfacePlayerContactToleranceMeters;
            if (jumping || explorer.radialVelocityMetersPerSecond != 0.0 || !resolved.onGround || fitted < feet ||
                fitted - std::min(startFeetMeters, feet) > limit) {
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
    if (volumetricCollisionActive) {
        applyVolumetricSurfaceContact(candidate, radiusMeters, relief, feet);
    } else {
        applySurfaceContact(candidate, radiusMeters, relief, feet, changed && !crossing);
    }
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
                            double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief,
                            core::WorkQueue* workQueue) {
    if (!explorer.flying) {
        explorer.hasAbsoluteFlightElevation = false;
    }
    if (seconds == 0.0 || (hasPlanetarySurfaceRelief(relief) && !explorer.terrainChartYawOffsetRadians)) {
        const auto previous = explorer;
        if (reanchorSurfaceExplorer(explorer, radiusMeters, relief)) {
            rotateSurfaceExplorerHorizontalVelocity(previous, explorer);
            const double feet = hasActiveAbsoluteFlightElevation(previous)
                                    ? previous.absoluteFlightElevationMeters
                                    : (readSurfaceExplorerGroundElevationMeters(previous, radiusMeters, relief) +
                                       previous.altitudeMeters);
            if (shouldUseVolumetricTerrainCollision(explorer, relief, radiusMeters,
                                                    {explorer.chartMeters.x, feet, explorer.chartMeters.y})) {
                applyVolumetricSurfaceContact(explorer, radiusMeters, relief, feet);
            } else {
                applySurfaceContact(explorer, radiusMeters, relief, feet, !explorer.flying);
            }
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
        if (!explorer.flying && !collision.hasActiveVolumetricTerrainCollision() &&
            shouldUseVolumetricTerrainCollision(
                explorer, relief, radiusMeters,
                {explorer.chartMeters.x, feetElevationMeters, explorer.chartMeters.y})) {
            double escapedFeetElevationMeters = feetElevationMeters;
            if (detail::resolveVolumetricWalkResumeEscape(explorer, *relief, radiusMeters,
                                                          escapedFeetElevationMeters)) {
                applyVolumetricSurfaceContact(explorer, radiusMeters, relief, escapedFeetElevationMeters);
                explorer.radialVelocityMetersPerSecond = 0.0;
                explorer.horizontalVelocityMetersPerSecond = {0.0, 0.0};
            }
        }
        const double resolvedFeetElevationMeters =
            hasActiveAbsoluteFlightElevation(explorer)
                ? explorer.absoluteFlightElevationMeters
                : (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters);
        const auto forward = explorer.flying ? view.look : glm::normalize(glm::cross(view.radialUp, view.right));
        const double inputScale = std::max(1.0, std::hypot(motion.forward, motion.lateral));
        const auto direction = (motion.forward * forward + motion.lateral * view.right) / inputScale;
        const double speed = explorer.flying ? computeSurfaceFlightSpeed(motion.cruiseMetersPerSecond,
                                                                         explorer.altitudeMeters, motion.accelerated)
                                             : (motion.accelerated ? sprintMetersPerSecond : walkMetersPerSecond);
        const double radialMotion =
            explorer.flying ? motion.forward * std::sin(explorer.pitchRadians) * speed / inputScale : 0.0;
        const auto tangent =
            (direction * speed - radialMotion * view.radialUp) / (radiusMeters + resolvedFeetElevationMeters);
        const auto projectedVelocity =
            (radiusMeters * glm::dvec2{tangent.x, tangent.z} - explorer.chartMeters * tangent.y) / view.radialUp.y;
        const double verticalSpeed =
            explorer.flying
                ? motion.vertical * computeSurfaceVerticalFlightSpeed(motion.cruiseMetersPerSecond,
                                                                      explorer.altitudeMeters, motion.accelerated)
                : explorer.radialVelocityMetersPerSecond;
        const auto feet = glm::dvec3{explorer.chartMeters.x, resolvedFeetElevationMeters, explorer.chartMeters.y};

        if (explorer.flying) {
            collision.deactivateVolumetricTerrainCollision();
            advanceSurfaceExplorerFlightSubstep(explorer, relief, radiusMeters, feet.y, freeAirFloorElevationMeters,
                                                projectedVelocity, verticalSpeed + radialMotion, maximumAltitudeMeters,
                                                remaining);
            motion.jump = false;
            continue;
        }

        const double timeLimit = std::min(remaining, maximumSurfaceCollisionStepSeconds);
        const double radialSpeedBound = std::max(std::abs(verticalSpeed), motion.jump ? jumpMetersPerSecond : 0.0) +
                                        surfaceGravityMetersPerSecondSquared * timeLimit;
        const double horizontalSpeedBound =
            std::max(glm::length(projectedVelocity), glm::length(explorer.horizontalVelocityMetersPerSecond));
        const double speedBound = horizontalSpeedBound + radialSpeedBound;
        const double step = speedBound * timeLimit > maximumSurfaceCollisionTravelMeters
                                ? maximumSurfaceCollisionTravelMeters / speedBound
                                : timeLimit;
        remaining -= step;
        constexpr double maximumGroundedAltitudeMeters = maximumWalkingStepHeightMeters + surfacePlayerSkinMeters;
        const bool treatedAsGrounded = explorer.grounded && explorer.radialVelocityMetersPerSecond <= 0.0 &&
                                       (explorer.altitudeMeters <= maximumGroundedAltitudeMeters || !explorer.flying);
        const glm::dvec2 horizontalVelocity = updateSurfaceExplorerHorizontalVelocity(
            explorer.horizontalVelocityMetersPerSecond, projectedVelocity, treatedAsGrounded, step);
        SurfaceExplorer candidate;
        SurfacePlayerCollisionResult resolved;
        const auto attempt = [&](glm::dvec2 velocity, double pitchSpeed) {
            resolved =
                collision.move(explorer, relief, radiusMeters, feet, {velocity.x, 0.0, velocity.y}, pitchSpeed,
                               verticalSpeed, motion.jump, surfaceGravityMetersPerSecondSquared, step, workQueue);
            return resolveSurfaceStep(explorer, candidate, radiusMeters, relief, feet.y, motion.jump, velocity,
                                      resolved, collision.hasActiveVolumetricTerrainCollision());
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
        const bool volumetricCollisionActive = collision.hasActiveVolumetricTerrainCollision();
        explorer = candidate;
        if (volumetricCollisionActive) {
            explorer.altitudeMeters = std::min(explorer.altitudeMeters, maximumAltitudeMeters);
        } else {
            explorer.altitudeMeters =
                explorer.radialVelocityMetersPerSecond == 0.0 && explorer.altitudeMeters < surfacePlayerSkinMeters
                    ? 0.0
                    : std::min(explorer.altitudeMeters, maximumAltitudeMeters);
        }
        explorer.grounded = resolved.onGround;
        explorer.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};
        const double newFeetElevationMeters =
            readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters;
        const double stepDeltaMeters = newFeetElevationMeters - feet.y;
        const bool steppedVertically = resolved.startedOnGround && resolved.onGround &&
                                       std::abs(stepDeltaMeters) >= minimumStepSmoothingDeltaMeters;
        if (!chartChanged && !steppedVertically && step > 1.0e-5) {
            absorbBlockedHorizontalMomentum(explorer, previousChartMeters, step);
        }
        updateSurfaceExplorerVerticalFeel(explorer, radiusMeters, relief, resolved.startedOnGround, resolved.onGround,
                                          motion.jump, stepDeltaMeters, resolved.impactSpeedMetersPerSecond, step);
        motion.jump = false;
    }
}

} // namespace derivean::engine::surfaceExplorer
