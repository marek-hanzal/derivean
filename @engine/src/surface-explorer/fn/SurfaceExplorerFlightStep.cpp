#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cstdint>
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
        // skips terrain collision checks above elevated regional relief.
        const bool hasRegionalMargins =
            planetary.hasImpactCraters || (planetary.usesCrustalSurfaceGrid && !planetary.isUniformElevation);
        const bool hasActiveLandforms =
            planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms;
        if (hasRegionalMargins || hasActiveLandforms) {
            maximumElevation += (hasRegionalMargins ? 2'500.0 : 0.0) + (hasActiveLandforms ? 1'200.0 : 0.0);
        } else if (planetary.hasSolidifiedBasaltCrust) {
            maximumElevation += 12.0;
        }
    }
    if (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        maximumElevation = std::max(maximumElevation, relief->localFlow->maximumElevationMeters);
    }
    return maximumElevation;
}

std::optional<double> computeFreeAirFlightStepSeconds(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                      double radiusMeters, double feetElevationMeters,
                                                      double freeAirFloorElevationMeters, glm::dvec2 projectedVelocity,
                                                      double totalVerticalVelocity, double remainingSeconds) noexcept {
    if (!explorer.flying || (feetElevationMeters <= freeAirFloorElevationMeters && explorer.altitudeMeters <= 6.0)) {
        return std::nullopt;
    }
    const double horizontalSpeed = glm::length(projectedVelocity);
    const bool aboveAllPeaks = feetElevationMeters > freeAirFloorElevationMeters;
    double freeAirStep = remainingSeconds;
    if (horizontalSpeed > 0.0) {
        const double maximumHorizontalDistance =
            aboveAllPeaks ? (0.5 * reanchorDistanceMeters) : std::clamp(explorer.altitudeMeters * 2.0, 4.0, 2048.0);
        freeAirStep = std::min(freeAirStep, maximumHorizontalDistance / horizontalSpeed);
    }
    if (totalVerticalVelocity < 0.0) {
        const double clearance = aboveAllPeaks ? (feetElevationMeters - freeAirFloorElevationMeters)
                                               : std::max(0.0, explorer.altitudeMeters - 4.0);
        freeAirStep = std::min(freeAirStep, clearance / (-totalVerticalVelocity));
    }
    if (!(freeAirStep > 1.0e-6)) {
        return std::nullopt;
    }
    const bool highSpeedFlight = horizontalSpeed > highSpeedFlightNonBlockingSpeedMetersPerSecond;
    const regionalCrustCascade::RegionalCascadeSamplingOptions highSpeedOptions{
        .anchorDistanceMeters = 0.0,
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
    };
    const double nextFeetElevation = feetElevationMeters + totalVerticalVelocity * freeAirStep;
    bool clearOfTerrain = aboveAllPeaks && nextFeetElevation >= freeAirFloorElevationMeters;
    if (!clearOfTerrain && relief != nullptr) {
        const auto checkClear = [&](double fraction) noexcept {
            const glm::dvec2 sampleChart = explorer.chartMeters + projectedVelocity * (freeAirStep * fraction);
            const glm::dvec3 sampleDirection = glm::normalize(
                surfaceDirectionToWorld(explorer, {sampleChart.x / radiusMeters, 1.0, sampleChart.y / radiusMeters}));
            double sampleGround = 0.0;
            if (highSpeedFlight) {
                std::uint32_t hint = invalidDelaunayTriangleHint;
                sampleGround = surfaceVoxelColumnElevationMeters(
                    sampleSurfaceReliefWithHint(*relief, sampleDirection, hint, nullptr, &highSpeedOptions, nullptr,
                                                true)
                        .column);
            } else {
                sampleGround = sampleSurfaceReliefElevationMeters(*relief, sampleDirection, radiusMeters);
            }
            const double sampleFeet = feetElevationMeters + totalVerticalVelocity * (freeAirStep * fraction);
            return sampleFeet >= sampleGround + 4.0;
        };
        clearOfTerrain = checkClear(0.5) && checkClear(1.0);
    } else if (!clearOfTerrain) {
        clearOfTerrain = nextFeetElevation >= 4.0;
    }
    return clearOfTerrain ? std::optional<double>{freeAirStep} : std::nullopt;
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

bool tryAdvanceFreeAirFlightSubstep(SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                                    double feetElevationMeters, double freeAirFloorElevationMeters,
                                    glm::dvec2 projectedVelocity, double totalVerticalVelocity,
                                    double maximumAltitudeMeters, double& remainingSecondsInOut) noexcept {
    const auto freeAirStep = computeFreeAirFlightStepSeconds(explorer, relief, radiusMeters, feetElevationMeters,
                                                             freeAirFloorElevationMeters, projectedVelocity,
                                                             totalVerticalVelocity, remainingSecondsInOut);
    if (!freeAirStep) {
        return false;
    }
    remainingSecondsInOut -= *freeAirStep;
    const double targetFeetElevationMeters = feetElevationMeters + totalVerticalVelocity * (*freeAirStep);
    const bool highSpeedFlight = explorer.hasAbsoluteFlightElevation &&
                                 glm::length(projectedVelocity) > highSpeedFlightNonBlockingSpeedMetersPerSecond;
    explorer.chartMeters += projectedVelocity * (*freeAirStep);
    static_cast<void>(reanchorSurfaceExplorer(explorer, radiusMeters, relief));
    applySurfaceContact(explorer, radiusMeters, relief, targetFeetElevationMeters, false, highSpeedFlight);
    synchronizeFlightElevationState(explorer, explorer.absoluteFlightElevationMeters, maximumAltitudeMeters);
    explorer.grounded = false;
    resetSurfaceExplorerMotionState(explorer);
    explorer.lastObservedFlightVelocityMetersPerSecond = projectedVelocity;
    return true;
}

} // namespace derivean::engine::surfaceExplorer
