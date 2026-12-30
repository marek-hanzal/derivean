#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStackGate.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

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
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    if (const auto volumetricTopMeters = detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
            explorer, relief, radiusMeters, explorer.chartMeters, triangleHint)) {
        return *volumetricTopMeters;
    }
    return detail::evaluateContinuousSurfaceElevationMeters(explorer, radiusMeters, relief, explorer.chartMeters);
}

} // namespace

void settleSurfaceLanding(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept {
    if (hasPlanetarySurfaceRelief(&relief)) {
        alignTerrainChart(explorer, radiusMeters);
    }
    const double supportElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, relief);
    const auto volumetricFootprintMaximum =
        detail::evaluateVolumetricFootprintMaximumElevationMeters(explorer, relief, radiusMeters, explorer.chartMeters);
    const double footprintMaximumElevationMeters =
        volumetricFootprintMaximum.has_value()
            ? *volumetricFootprintMaximum
            : detail::computeContinuousFootprintMaximumElevationMeters(explorer, radiusMeters, relief);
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
    const auto previousExplorer = explorer;
    const double beforeElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, previous);
    const bool chartChanged = hasPlanetarySurfaceRelief(&next) && alignTerrainChart(explorer, radiusMeters);
    if (chartChanged) {
        rotateSurfaceExplorerHorizontalVelocity(previousExplorer, explorer);
    }
    const glm::dvec3 observerDirectionUnit = surfaceGroundDirection(explorer, radiusMeters);
    if (!surfaceVolumetricTerrain::isGeologicalVolumeStackActiveAtDirection(&next, observerDirectionUnit,
                                                                            radiusMeters)) {
        static_cast<void>(stratifiedContinuum::ensureNearFieldStratifiedMatterVolumeTiles(&next, observerDirectionUnit,
                                                                                          radiusMeters, workQueue));
    }
    const double afterElevationMeters = sampleAuthoritativeSupportElevationMeters(explorer, radiusMeters, next);
    const double feetMeters = hasActiveAbsoluteFlightElevation(explorer)
                                  ? explorer.absoluteFlightElevationMeters
                                  : (beforeElevationMeters + explorer.altitudeMeters);
    if (surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&next) &&
        (explorer.insideSurfaceGap || feetMeters < afterElevationMeters - surfacePlayerContactToleranceMeters) &&
        detail::hasOpenVolumetricCavityAtFeet(explorer, next, radiusMeters, explorer.chartMeters, feetMeters,
                                              afterElevationMeters)) {
        explorer.altitudeMeters = feetMeters - afterElevationMeters;
        explorer.insideSurfaceGap = explorer.altitudeMeters < -surfacePlayerContactToleranceMeters;
        if (explorer.flying) {
            explorer.absoluteFlightElevationMeters = feetMeters;
            explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
            explorer.hasAbsoluteFlightElevation = true;
        } else {
            explorer.hasAbsoluteFlightElevation = false;
            explorer.absoluteFlightElevationMeters = 0.0;
            explorer.synchronizedFlightAltitudeMeters = 0.0;
        }
        clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &next);
        return;
    }
    const bool grounded =
        !explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    const double requestedMeters = grounded ? afterElevationMeters : std::max(afterElevationMeters, feetMeters);
    const double fittedMeters = [&]() noexcept -> double {
        if (const auto volumetricFootprintMaximum = detail::evaluateVolumetricFootprintMaximumElevationMeters(
                explorer, next, radiusMeters, explorer.chartMeters)) {
            if (requestedMeters == feetMeters && !chartChanged && *volumetricFootprintMaximum > requestedMeters) {
                const auto previousFootprintMaximum = detail::evaluateVolumetricFootprintMaximumElevationMeters(
                    previousExplorer, previous, radiusMeters, previousExplorer.chartMeters);
                if (previousFootprintMaximum.has_value() &&
                    std::abs(*volumetricFootprintMaximum - *previousFootprintMaximum) <=
                        surfacePlayerContactToleranceMeters) {
                    return requestedMeters;
                }
            }
            return std::max(requestedMeters, *volumetricFootprintMaximum);
        }
        return detail::fitSurfaceFeetElevationMeters(explorer, radiusMeters, next, requestedMeters,
                                                     requestedMeters == feetMeters && !chartChanged ? &previous
                                                                                                    : nullptr);
    }();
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
    bool usedVolumetricSupport = false;
    if (relief != nullptr) {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        if (const auto volumetricTopMeters = detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
                explorer, *relief, radiusMeters, explorer.chartMeters, triangleHint)) {
            supportElevationMeters = *volumetricTopMeters;
            usedVolumetricSupport = true;
        } else if (allowNonBlockingGroundSample && !refitFootprint) {
            const regionalCrustCascade::RegionalCascadeSamplingOptions nonBlockingOptions{
                .anchorDistanceMeters = 0.0,
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = true,
            };
            supportElevationMeters = detail::evaluateContinuousSurfaceElevationMeters(
                explorer, radiusMeters, *relief, explorer.chartMeters, &nonBlockingOptions);
        } else {
            supportElevationMeters =
                detail::evaluateContinuousSurfaceElevationMeters(explorer, radiusMeters, *relief, explorer.chartMeters);
        }
    }
    if (usedVolumetricSupport && relief != nullptr &&
        feetElevationMeters < supportElevationMeters - surfacePlayerContactToleranceMeters &&
        detail::hasOpenVolumetricCavityAtFeet(explorer, *relief, radiusMeters, explorer.chartMeters,
                                              feetElevationMeters, supportElevationMeters)) {
        explorer.altitudeMeters = feetElevationMeters - supportElevationMeters;
        explorer.insideSurfaceGap = true;
        if (explorer.flying) {
            explorer.absoluteFlightElevationMeters = feetElevationMeters;
            explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
            explorer.hasAbsoluteFlightElevation = true;
        } else {
            explorer.hasAbsoluteFlightElevation = false;
            explorer.absoluteFlightElevationMeters = 0.0;
            explorer.synchronizedFlightAltitudeMeters = 0.0;
        }
        return;
    }
    double fittedMeters = feetElevationMeters;
    if (refitFootprint && relief != nullptr) {
        if (usedVolumetricSupport) {
            if (const auto volumetricFootprintMaximum = detail::evaluateVolumetricFootprintMaximumElevationMeters(
                    explorer, *relief, radiusMeters, explorer.chartMeters)) {
                fittedMeters = std::max(feetElevationMeters, *volumetricFootprintMaximum);
            }
        } else {
            fittedMeters = fitSurfaceFootprintMeters(explorer, radiusMeters, *relief, feetElevationMeters);
        }
    }
    placeFeet(explorer, supportElevationMeters, feetElevationMeters, fittedMeters);
}

} // namespace derivean::engine::surfaceExplorer
