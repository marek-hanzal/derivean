#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {
namespace {

void setFeet(SurfaceExplorer& explorer, double supportElevationMeters, double feetMeters) noexcept {
    explorer.insideSurfaceGap = false;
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

void placeFeet(SurfaceExplorer& explorer, double supportElevationMeters, double previousMeters,
               double fittedMeters) noexcept {
    if ((fittedMeters > previousMeters && explorer.radialVelocityMetersPerSecond < 0.0) ||
        (fittedMeters < previousMeters && explorer.radialVelocityMetersPerSecond > 0.0)) {
        explorer.radialVelocityMetersPerSecond = 0.0;
    }
    setFeet(explorer, supportElevationMeters, fittedMeters);
}

[[nodiscard]] double sampleAuthoritativeSupportElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                               const SurfaceRelief& relief) noexcept {
    return readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
}

} // namespace

void settleSurfaceLanding(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept {
    if (hasPlanetarySurfaceRelief(&relief)) {
        alignTerrainChart(explorer, radiusMeters);
    }
    const double supportElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, relief);
    const double footprintMaximumElevationMeters =
        detail::computeContinuousFootprintMaximumElevationMeters(explorer, radiusMeters, relief);
    const double landingElevationMeters = std::isfinite(footprintMaximumElevationMeters)
                                              ? std::max(supportElevationMeters, footprintMaximumElevationMeters)
                                              : supportElevationMeters;
    explorer.radialVelocityMetersPerSecond = 0.0;
    resetSurfaceExplorerMotionState(explorer);
    explorer.grounded = true;
    setFeet(explorer, supportElevationMeters, landingElevationMeters);
    explorer.hasAbsoluteFlightElevation = false;
    explorer.absoluteFlightElevationMeters = 0.0;
    explorer.synchronizedFlightAltitudeMeters = 0.0;
}

void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next, core::WorkQueue* workQueue) noexcept {
    static_cast<void>(workQueue);
    const auto previousExplorer = explorer;
    const double beforeElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, previous);
    const bool chartChanged = hasPlanetarySurfaceRelief(&next) && alignTerrainChart(explorer, radiusMeters);
    if (chartChanged) {
        rotateSurfaceExplorerHorizontalVelocity(previousExplorer, explorer);
    }
    const double afterElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, next);
    const double feetMeters = hasActiveAbsoluteFlightElevation(explorer)
                                  ? explorer.absoluteFlightElevationMeters
                                  : (beforeElevationMeters + explorer.altitudeMeters);
    const bool grounded =
        !explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    const double requestedMeters = grounded ? afterElevationMeters : std::max(afterElevationMeters, feetMeters);
    const double fittedMeters =
        detail::fitSurfaceFeetElevationMeters(explorer, radiusMeters, next, requestedMeters,
                                              requestedMeters == feetMeters && !chartChanged ? &previous : nullptr);
    if (fittedMeters != feetMeters || beforeElevationMeters != afterElevationMeters || explorer.insideSurfaceGap) {
        placeFeet(explorer, afterElevationMeters, feetMeters, fittedMeters);
        if (!grounded || std::abs(fittedMeters - feetMeters) > maximumStepSmoothingTriggerMeters) {
            explorer.stepSmoothingOffsetMeters = 0.0;
        }
    } else if (explorer.flying) {
        explorer.absoluteFlightElevationMeters = fittedMeters;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.hasAbsoluteFlightElevation = true;
    }
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &next);
}

void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool refitFootprint, bool allowNonBlockingGroundSample) noexcept {
    double supportElevationMeters = 0.0;
    if (relief != nullptr) {
        if (allowNonBlockingGroundSample && !refitFootprint) {
            const regionalCrustCascade::RegionalCascadeSamplingOptions nonBlockingOptions{
                .anchorDistanceMeters = 0.0,
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = true,
            };
            supportElevationMeters = detail::evaluateContinuousSurfaceElevationMeters(
                explorer, radiusMeters, *relief, explorer.chartMeters, &nonBlockingOptions);
        } else {
            supportElevationMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief);
        }
    }
    double fittedMeters = feetElevationMeters;
    if (refitFootprint && relief != nullptr) {
        fittedMeters = std::max(fitSurfaceFootprintMeters(explorer, radiusMeters, *relief, feetElevationMeters),
                                supportElevationMeters);
    }
    placeFeet(explorer, supportElevationMeters, feetElevationMeters, fittedMeters);
}

} // namespace derivean::engine::surfaceExplorer
