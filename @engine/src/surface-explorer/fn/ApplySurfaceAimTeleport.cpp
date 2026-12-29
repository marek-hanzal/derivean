#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double walkLandingClearanceMeters = 0.35;
constexpr double minimumFlightTeleportClearanceMeters = 4.0;
constexpr double longRangeTeleportReanchorMeters = 5'000.0;
constexpr double minimumSignedVolumetricWalkAltitudeMeters = -256.0;

[[nodiscard]] double computeFlightTeleportClearanceMeters(const SurfaceExplorer& explorer) noexcept {
    const double safeAltitudeMeters = std::clamp(explorer.altitudeMeters, 0.0, maximumSurfaceAltitudeMeters);
    const double cosinePitch = std::clamp(std::cos(explorer.pitchRadians), 0.0, 1.0);
    return std::clamp(safeAltitudeMeters * cosinePitch * cosinePitch * cosinePitch,
                      minimumFlightTeleportClearanceMeters,
                      std::max(minimumFlightTeleportClearanceMeters, safeAltitudeMeters));
}

[[nodiscard]] bool hasSignedVolumetricWalkTerrain(const SurfaceRelief* relief) noexcept {
    return surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief);
}

} // namespace

SurfaceExplorer relocateSurfaceAimExplorer(const SurfaceExplorer& explorer, glm::dvec3 unitDirection,
                                           double radiusMeters, const SurfaceRelief* relief,
                                           bool forceReferenceReanchor) noexcept {
    SurfaceExplorer sourceExplorer = explorer;
    if (hasPlanetarySurfaceRelief(relief) && !sourceExplorer.terrainChartYawOffsetRadians) {
        static_cast<void>(alignTerrainChart(sourceExplorer, radiusMeters));
    }
    SurfaceExplorer destinationExplorer = relocateSurfaceExplorer(sourceExplorer, unitDirection, radiusMeters);
    if (hasPlanetarySurfaceRelief(relief)) {
        static_cast<void>(alignTerrainChart(destinationExplorer, radiusMeters));
    } else if (forceReferenceReanchor) {
        destinationExplorer = placeSurfaceExplorer(unitDirection);
        destinationExplorer.yawRadians = explorer.yawRadians;
        destinationExplorer.pitchRadians = explorer.pitchRadians;
        destinationExplorer.flying = explorer.flying;
    }
    return destinationExplorer;
}

SurfaceAimTeleportDestination finalizeSurfaceAimTeleportDestination(const SurfaceExplorer& explorer,
                                                                    const SurfaceRelief* relief, double radiusMeters,
                                                                    glm::dvec3 hitDirectionUnit,
                                                                    double sampledSupportMeters,
                                                                    double rayHitDistanceMeters) noexcept {
    const double chordLength = glm::length(hitDirectionUnit - surfaceGroundDirection(explorer, radiusMeters));
    const double surfaceArcMeters = 2.0 * radiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
    const bool exceedsLongRange = surfaceArcMeters > longRangeTeleportReanchorMeters;
    const SurfaceExplorer destinationExplorer =
        relocateSurfaceAimExplorer(explorer, hitDirectionUnit, radiusMeters, relief, exceedsLongRange);
    const bool chartChanged = destinationExplorer.surfaceGridOriginCells != explorer.surfaceGridOriginCells ||
                              glm::dot(destinationExplorer.up, explorer.up) < 1.0 - 1.0e-12;

    const double groundMeters = readSurfaceExplorerGroundElevationMeters(destinationExplorer, radiusMeters, relief);
    double footprintMaximumMeters = groundMeters;
    bool usedVolumetricFootprint = false;
    if (relief != nullptr) {
        if (const auto volumetricFootprintMaximum = detail::evaluateVolumetricFootprintMaximumElevationMeters(
                destinationExplorer, *relief, radiusMeters, destinationExplorer.chartMeters)) {
            footprintMaximumMeters = *volumetricFootprintMaximum;
            usedVolumetricFootprint = true;
        } else {
            const double sampledFootprintMaximum =
                detail::computeContinuousFootprintMaximumElevationMeters(destinationExplorer, radiusMeters, *relief);
            if (std::isfinite(sampledFootprintMaximum)) {
                footprintMaximumMeters = sampledFootprintMaximum;
            }
        }
    }
    const double hitSupportMeters = usedVolumetricFootprint
                                        ? std::max(groundMeters, footprintMaximumMeters)
                                        : std::max({groundMeters, footprintMaximumMeters, sampledSupportMeters});

    const double clearanceAboveSupportMeters =
        explorer.flying ? computeFlightTeleportClearanceMeters(explorer) : walkLandingClearanceMeters;
    const double targetAltitudeMeters =
        std::clamp((hitSupportMeters + clearanceAboveSupportMeters) - groundMeters, 0.0, maximumSurfaceAltitudeMeters);
    return SurfaceAimTeleportDestination{
        .unitDirection = hitDirectionUnit,
        .hitSurfaceElevationMeters = sampledSupportMeters,
        .hitSupportElevationMeters = hitSupportMeters,
        .targetFeetElevationMeters = groundMeters + targetAltitudeMeters,
        .targetAltitudeMeters = targetAltitudeMeters,
        .rayHitDistanceMeters = rayHitDistanceMeters,
        .requiresLongRangeReanchor = exceedsLongRange || chartChanged,
    };
}

SurfaceAimTeleportDestination finalizeVolumetricSurfaceAimTeleportDestination(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::dvec3 hitDirectionUnit,
    glm::dvec3 walkTargetDirectionUnit, double hitSurfaceElevationMeters, double walkTargetFeetElevationMeters,
    double rayHitDistanceMeters) noexcept {
    const glm::dvec3 chosenDirectionUnit = explorer.flying ? hitDirectionUnit : walkTargetDirectionUnit;
    const double chordLength = glm::length(chosenDirectionUnit - surfaceGroundDirection(explorer, radiusMeters));
    const double surfaceArcMeters = 2.0 * radiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
    const bool exceedsLongRange = surfaceArcMeters > longRangeTeleportReanchorMeters;
    const SurfaceExplorer destinationExplorer =
        relocateSurfaceAimExplorer(explorer, chosenDirectionUnit, radiusMeters, relief, exceedsLongRange);
    const bool chartChanged = destinationExplorer.surfaceGridOriginCells != explorer.surfaceGridOriginCells ||
                              glm::dot(destinationExplorer.up, explorer.up) < 1.0 - 1.0e-12;
    const double groundMeters = readSurfaceExplorerGroundElevationMeters(destinationExplorer, radiusMeters, relief);

    double targetFeetElevationMeters = walkTargetFeetElevationMeters;
    double targetAltitudeMeters = targetFeetElevationMeters - groundMeters;
    if (explorer.flying) {
        const double flightClearanceMeters = computeFlightTeleportClearanceMeters(explorer);
        const double minimumFlightFeetMeters = std::max(groundMeters + minimumFlightTeleportClearanceMeters,
                                                        hitSurfaceElevationMeters + flightClearanceMeters);
        targetAltitudeMeters = std::clamp(minimumFlightFeetMeters - groundMeters, 0.0, maximumSurfaceAltitudeMeters);
        targetFeetElevationMeters = groundMeters + targetAltitudeMeters;
    } else {
        targetAltitudeMeters =
            std::clamp(targetAltitudeMeters, minimumSignedVolumetricWalkAltitudeMeters, maximumSurfaceAltitudeMeters);
        targetFeetElevationMeters = groundMeters + targetAltitudeMeters;
    }

    return SurfaceAimTeleportDestination{
        .unitDirection = chosenDirectionUnit,
        .hitSurfaceElevationMeters = hitSurfaceElevationMeters,
        .hitSupportElevationMeters = hitSurfaceElevationMeters,
        .targetFeetElevationMeters = targetFeetElevationMeters,
        .targetAltitudeMeters = targetAltitudeMeters,
        .rayHitDistanceMeters = rayHitDistanceMeters,
        .requiresLongRangeReanchor = exceedsLongRange || chartChanged,
    };
}

SurfaceExplorer applySurfaceAimTeleport(const SurfaceExplorer& explorer,
                                        const SurfaceAimTeleportDestination& destination, double radiusMeters,
                                        const SurfaceRelief* relief) noexcept {
    SurfaceExplorer relocated = relocateSurfaceAimExplorer(explorer, glm::normalize(destination.unitDirection),
                                                           radiusMeters, relief, destination.requiresLongRangeReanchor);
    relocated.radialVelocityMetersPerSecond = 0.0;
    relocated.horizontalVelocityMetersPerSecond = {0.0, 0.0};
    relocated.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};
    resetSurfaceExplorerMotionState(relocated);
    relocated.grounded = false;
    const bool allowSignedVolumetricWalk = !relocated.flying && hasSignedVolumetricWalkTerrain(relief);
    const double minimumAltitudeMeters = allowSignedVolumetricWalk ? minimumSignedVolumetricWalkAltitudeMeters : 0.0;
    relocated.altitudeMeters =
        std::isfinite(destination.targetAltitudeMeters)
            ? std::clamp(destination.targetAltitudeMeters, minimumAltitudeMeters, maximumSurfaceAltitudeMeters)
            : 0.0;
    relocated.insideSurfaceGap =
        allowSignedVolumetricWalk && relocated.altitudeMeters < -surfacePlayerContactToleranceMeters;
    if (relocated.flying) {
        synchronizeFlightElevationState(relocated, destination.targetFeetElevationMeters, maximumSurfaceAltitudeMeters);
    } else {
        relocated.hasAbsoluteFlightElevation = false;
        relocated.absoluteFlightElevationMeters = 0.0;
        relocated.synchronizedFlightAltitudeMeters = 0.0;
    }
    return relocated;
}

} // namespace derivean::engine::surfaceExplorer
