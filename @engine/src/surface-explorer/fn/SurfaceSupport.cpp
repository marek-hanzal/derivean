#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {
namespace {

void setFeet(SurfaceExplorer& explorer, const SurfaceVoxelColumn& column, double feetMeters) noexcept {
    explorer.insideSurfaceGap = hasSurfaceGap(column) && feetMeters < column.ceilingLayer * surfaceVoxelHeightMeters;
    const double supportElevationMeters = detail::readSurfaceSupportElevationMeters(column, explorer.insideSurfaceGap);
    explorer.altitudeMeters = std::max(0.0, feetMeters - supportElevationMeters);
    if (explorer.flying) {
        explorer.absoluteFlightElevationMeters = supportElevationMeters + explorer.altitudeMeters;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.hasAbsoluteFlightElevation = true;
    } else {
        explorer.hasAbsoluteFlightElevation = false;
        explorer.absoluteFlightElevationMeters = 0.0;
        explorer.synchronizedFlightAltitudeMeters = 0.0;
    }
}

void placeFeet(SurfaceExplorer& explorer, const SurfaceVoxelColumn& column, double previousMeters,
               double fittedMeters) noexcept {
    if ((fittedMeters > previousMeters && explorer.radialVelocityMetersPerSecond < 0.0) ||
        (fittedMeters < previousMeters && explorer.radialVelocityMetersPerSecond > 0.0)) {
        explorer.radialVelocityMetersPerSecond = 0.0;
    }
    setFeet(explorer, column, fittedMeters);
}

} // namespace

void settleSurfaceLanding(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept {
    if (hasPlanetarySurfaceRelief(&relief)) {
        alignTerrainChart(explorer, radiusMeters);
    }
    const auto column = sampleSurfaceVoxelColumn(relief, surfaceGroundDirection(explorer, radiusMeters));
    double landing = surfaceVoxelColumnElevationMeters(column);
    detail::visitSurfaceFootprint(explorer, radiusMeters, relief, [&](glm::dvec3, const SurfaceVoxelColumn& neighbor) {
        landing = std::max(landing, surfaceVoxelColumnElevationMeters(neighbor));
    });
    explorer.radialVelocityMetersPerSecond = 0.0;
    resetSurfaceExplorerMotionState(explorer);
    explorer.grounded = true;
    setFeet(explorer, column, landing);
    explorer.hasAbsoluteFlightElevation = false;
    explorer.absoluteFlightElevationMeters = 0.0;
    explorer.synchronizedFlightAltitudeMeters = 0.0;
}

void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next) noexcept {
    const auto previousExplorer = explorer;
    const auto before = sampleSurfaceVoxelColumn(previous, surfaceGroundDirection(explorer, radiusMeters));
    const bool chartChanged = hasPlanetarySurfaceRelief(&next) && alignTerrainChart(explorer, radiusMeters);
    if (chartChanged) {
        rotateSurfaceExplorerHorizontalVelocity(previousExplorer, explorer);
    }
    const auto after = sampleSurfaceVoxelColumn(next, surfaceGroundDirection(explorer, radiusMeters));
    const double feet =
        hasActiveAbsoluteFlightElevation(explorer)
            ? explorer.absoluteFlightElevationMeters
            : (detail::readSurfaceSupportElevationMeters(before, explorer.insideSurfaceGap) + explorer.altitudeMeters);
    const bool grounded =
        !explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    const bool below =
        hasSurfaceGap(after) && (hasSurfaceGap(before) ? explorer.insideSurfaceGap
                                                       : feet <= detail::computeHighestFeetInSurfaceGapMeters(after));
    const double floor = detail::readSurfaceSupportElevationMeters(after, below);
    double requested = grounded ? floor : std::max(floor, feet);
    if (below && floor <= detail::computeHighestFeetInSurfaceGapMeters(after)) {
        requested = std::min(requested, detail::computeHighestFeetInSurfaceGapMeters(after));
    }
    const double fitted = detail::fitSurfaceFeetElevationMeters(
        explorer, radiusMeters, next, requested, requested == feet && !chartChanged ? &previous : nullptr);
    if (fitted != feet || before != after || (explorer.insideSurfaceGap && !hasSurfaceGap(after))) {
        placeFeet(explorer, after, feet, fitted);
        if (!grounded || std::abs(fitted - feet) > maximumStepSmoothingTriggerMeters) {
            explorer.stepSmoothingOffsetMeters = 0.0;
        }
    } else if (explorer.flying) {
        explorer.absoluteFlightElevationMeters = fitted;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.hasAbsoluteFlightElevation = true;
    }
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &next);
}

void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool refitFootprint, bool allowNonBlockingGroundSample) noexcept {
    SurfaceVoxelColumn column{};
    if (relief != nullptr) {
        const glm::dvec3 direction = surfaceGroundDirection(explorer, radiusMeters);
        if (allowNonBlockingGroundSample && !refitFootprint) {
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const regionalCrustCascade::RegionalCascadeSamplingOptions nonBlockingOptions{
                .anchorDistanceMeters = 0.0,
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = true,
            };
            column = sampleSurfaceReliefWithHint(*relief, direction, hint, nullptr, &nonBlockingOptions, nullptr, true)
                         .column;
        } else {
            column = sampleSurfaceVoxelColumn(*relief, direction);
        }
    }
    double fitted = feetElevationMeters;
    if (refitFootprint && relief) {
        fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, *relief, feetElevationMeters);
    } else if (hasSurfaceGap(column) && fitted < column.ceilingLayer * surfaceVoxelHeightMeters) {
        fitted = std::min(fitted, detail::computeHighestFeetInSurfaceGapMeters(column));
    }
    placeFeet(explorer, column, feetElevationMeters, fitted);
}

} // namespace derivean::engine::surfaceExplorer
