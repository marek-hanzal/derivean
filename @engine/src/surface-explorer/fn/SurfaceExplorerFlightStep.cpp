#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

double maximumReliefElevationMeters(const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    double maximumElevation = surfaceVoxelColumnElevationMeters(relief->reference);
    if (relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        const auto& planetary = *relief->planetaryCells;
        maximumElevation = planetary.maximumTopLayer * surfaceVoxelHeightMeters;
        // Include conservative regional Stage A/B peak and crater rim envelope so free-air flight never
        // skips terrain clearance checks above elevated regional relief.
        const bool hasRegionalMargins = planetary.hasImpactCraters;
        const bool hasActiveLandforms =
            planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms;
        if (hasRegionalMargins || hasActiveLandforms) {
            maximumElevation += (hasRegionalMargins ? 2'500.0 : 0.0) + (hasActiveLandforms ? 1'200.0 : 0.0);
        } else if (planetary.hasSolidifiedBasaltCrust) {
            maximumElevation += 12.0;
        }
        if (surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief)) {
            constexpr double volumetricMaximumOverhangAndSnowMarginMeters = 24.0;
            maximumElevation += volumetricMaximumOverhangAndSnowMarginMeters;
        }
    }
    if (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        maximumElevation = std::max(maximumElevation, relief->localFlow->maximumElevationMeters);
    }
    return maximumElevation;
}

void synchronizeFlightElevationState(SurfaceExplorer& explorer, double feetElevationMeters,
                                     double maximumAltitudeMeters) noexcept {
    if (!explorer.flying) {
        explorer.hasAbsoluteFlightElevation = false;
        explorer.absoluteFlightElevationMeters = 0.0;
        explorer.synchronizedFlightAltitudeMeters = 0.0;
        return;
    }
    const double clampedAltitudeMeters = std::min(explorer.altitudeMeters, maximumAltitudeMeters);
    const double altitudeReductionMeters = explorer.altitudeMeters - clampedAltitudeMeters;
    explorer.altitudeMeters = clampedAltitudeMeters;
    explorer.absoluteFlightElevationMeters = feetElevationMeters - altitudeReductionMeters;
    explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
    explorer.hasAbsoluteFlightElevation = true;
}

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

void advanceSurfaceExplorerFlightSubstep(SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                                         double feetElevationMeters, double freeAirFloorElevationMeters,
                                         glm::dvec2 desiredHorizontalVelocityMetersPerSecond,
                                         double desiredVerticalVelocityMetersPerSecond, double maximumAltitudeMeters,
                                         double& remainingSecondsInOut) noexcept {
    double stepSeconds = std::min(remainingSecondsInOut, maximumFlightSubstepSeconds);
    const double horizontalSpeedBound = std::max(glm::length(desiredHorizontalVelocityMetersPerSecond),
                                                 glm::length(explorer.horizontalVelocityMetersPerSecond));
    if (feetElevationMeters <= freeAirFloorElevationMeters && horizontalSpeedBound > 0.0) {
        constexpr double maximumNearGroundFlightTravelMeters = 4.0;
        stepSeconds = std::min(stepSeconds, maximumNearGroundFlightTravelMeters / horizontalSpeedBound);
    }
    stepSeconds = std::min(stepSeconds, remainingSecondsInOut);
    remainingSecondsInOut -= stepSeconds;

    const double clampedDesiredVerticalVelocity =
        std::clamp(desiredVerticalVelocityMetersPerSecond, -maximumVerticalFlightMetersPerSecond,
                   maximumVerticalFlightMetersPerSecond);
    const glm::dvec3 currentVelocity{explorer.horizontalVelocityMetersPerSecond.x,
                                     explorer.horizontalVelocityMetersPerSecond.y,
                                     explorer.radialVelocityMetersPerSecond};
    const glm::dvec3 desiredVelocity{desiredHorizontalVelocityMetersPerSecond.x,
                                     desiredHorizontalVelocityMetersPerSecond.y, clampedDesiredVerticalVelocity};
    const glm::dvec3 updatedVelocity =
        updateSurfaceExplorerFlightVelocity(currentVelocity, desiredVelocity, stepSeconds);
    const glm::dvec2 horizontalVelocity{updatedVelocity.x, updatedVelocity.y};
    const double verticalVelocity = updatedVelocity.z;

    const SurfaceExplorer previousExplorer = explorer;
    explorer.chartMeters += horizontalVelocity * stepSeconds;
    explorer.horizontalVelocityMetersPerSecond = horizontalVelocity;
    explorer.radialVelocityMetersPerSecond = verticalVelocity;
    if (reanchorSurfaceExplorer(explorer, radiusMeters, relief)) {
        rotateSurfaceExplorerHorizontalVelocity(previousExplorer, explorer);
    }

    const double supportElevationMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
    double floorElevationMeters = supportElevationMeters;
    if (relief != nullptr && feetElevationMeters <= freeAirFloorElevationMeters &&
        surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief)) {
        if (const auto footprintMaximumMeters = detail::evaluateVolumetricFootprintMaximumElevationMeters(
                explorer, *relief, radiusMeters, explorer.chartMeters)) {
            floorElevationMeters = std::max(floorElevationMeters, *footprintMaximumMeters);
        }
    }
    const double safeMaximumAltitudeMeters = std::max(0.0, maximumAltitudeMeters);
    const double minimumFeetElevationMeters =
        floorElevationMeters + std::min(flightMinimumGroundClearanceMeters, safeMaximumAltitudeMeters);
    const double maximumFeetElevationMeters =
        std::max(supportElevationMeters + safeMaximumAltitudeMeters, minimumFeetElevationMeters);
    const double candidateFeetElevationMeters = feetElevationMeters + verticalVelocity * stepSeconds;
    const double resolvedFeetElevationMeters =
        std::clamp(candidateFeetElevationMeters, minimumFeetElevationMeters, maximumFeetElevationMeters);
    if (candidateFeetElevationMeters < minimumFeetElevationMeters) {
        explorer.radialVelocityMetersPerSecond = std::max(0.0, explorer.radialVelocityMetersPerSecond);
    } else if (candidateFeetElevationMeters > maximumFeetElevationMeters) {
        explorer.radialVelocityMetersPerSecond = std::min(0.0, explorer.radialVelocityMetersPerSecond);
    }

    explorer.insideSurfaceGap = false;
    explorer.grounded = false;
    explorer.altitudeMeters =
        std::clamp(resolvedFeetElevationMeters - supportElevationMeters, 0.0, maximumAltitudeMeters);
    synchronizeFlightElevationState(explorer, resolvedFeetElevationMeters, maximumAltitudeMeters);
    resetSurfaceExplorerVisualOffsets(explorer);
    explorer.lastObservedFlightVelocityMetersPerSecond = explorer.horizontalVelocityMetersPerSecond;
}

} // namespace derivean::engine::surfaceExplorer
