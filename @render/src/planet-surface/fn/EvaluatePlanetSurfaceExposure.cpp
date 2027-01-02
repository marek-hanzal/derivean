#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "planet-surface/fn/ProbePlanetSurfaceLuminance.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

constexpr int horizontalMeteringColumnCount = 5;
constexpr int verticalMeteringBandCount = 12;
constexpr double horizontalMeteringHalfSpan = 0.90;
constexpr double peripheralFieldOfViewMultiplier = 1.55;
constexpr double maximumVerticalMeteringHalfAngleRadians = 1.25;

[[nodiscard]] float evaluatePlanetSurfaceCameraExposureInternal(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double planetRadiusMeters, float tangentHalfFieldOfView, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, float& maximumExposureScaleOut) {
    maximumExposureScaleOut = nominalCameraExposureScale;
    if (relief == nullptr || !(planetRadiusMeters > 0.0) || !(tangentHalfFieldOfView > 0.0f) || !(aspectRatio > 0.0f)) {
        return nominalCameraExposureScale;
    }

    const glm::dvec3 observerFromCenter = view.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double observerRadiusMeters = glm::length(observerFromCenter);
    if (!(observerRadiusMeters > 0.0)) {
        return nominalCameraExposureScale;
    }
    const glm::dvec3 radialUpUnit = observerFromCenter / observerRadiusMeters;

    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const glm::dvec3 nadirWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, radialUpUnit);
    const engine::regionalCrustCascade::RegionalCascadeSamplingOptions nadirCascadeOptions{
        .anchorDistanceMeters = std::hypot(explorer.chartMeters.x, explorer.chartMeters.y),
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
    };
    double referenceGroundElevationMeters = 0.0;
    static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(
        *relief, nadirWorldDirection, triangleHint, &referenceGroundElevationMeters, &nadirCascadeOptions, nullptr,
        true, nullptr, engine::regionalLandscape::mesoscaleFilterWidthEndMeters));
    const double referenceSphereRadiusMeters =
        std::min(planetRadiusMeters + referenceGroundElevationMeters, observerRadiusMeters - 0.05);
    const double radiusRatio = std::clamp(referenceSphereRadiusMeters / observerRadiusMeters, 0.0, 1.0);
    const double horizonDipSine = std::sqrt(std::max(0.0, 1.0 - radiusRatio * radiusRatio));

    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{skyLayout.sunDirectionAndIrradianceScale.x,
                                                                  skyLayout.sunDirectionAndIrradianceScale.y,
                                                                  skyLayout.sunDirectionAndIrradianceScale.z});
    const double solarIrradianceScale = std::max(0.0, static_cast<double>(skyLayout.sunDirectionAndIrradianceScale.w));
    const SurfaceExposureAtmosphereProbe atmosphereProbe =
        evaluateSurfaceExposureAtmosphereProbe(nadirWorldDirection, planetRadiusMeters, referenceGroundElevationMeters,
                                               sunDirectionUnit, solarIrradianceScale, skyLayout, options);

    const double halfFieldOfViewRadians = std::atan(static_cast<double>(tangentHalfFieldOfView));
    const double maximumVerticalAngleRadians =
        std::min(halfFieldOfViewRadians * peripheralFieldOfViewMultiplier, maximumVerticalMeteringHalfAngleRadians);
    const double bandStepAngleRadians =
        (2.0 * maximumVerticalAngleRadians) / static_cast<double>(verticalMeteringBandCount);
    const glm::dvec3 columnUpUnit = glm::normalize(viewUp);
    const double upRadialDot = glm::dot(radialUpUnit, columnUpUnit);

    std::array<double, static_cast<std::size_t>(horizontalMeteringColumnCount)> columnLuminanceSums{};
    std::array<double, static_cast<std::size_t>(horizontalMeteringColumnCount)> columnWeightSums{};
    const auto evaluateMeteringColumn = [&](std::size_t columnSlot) noexcept {
        const int columnIndex = static_cast<int>(columnSlot);
        std::uint32_t localTriangleHint = triangleHint;
        const double horizontalNormalized =
            -horizontalMeteringHalfSpan +
            (2.0 * horizontalMeteringHalfSpan) *
                (static_cast<double>(columnIndex) / static_cast<double>(horizontalMeteringColumnCount - 1));
        const glm::dvec3 columnForwardUnit = glm::normalize(
            view.look + view.right * (horizontalNormalized * static_cast<double>(tangentHalfFieldOfView) *
                                      static_cast<double>(aspectRatio)));
        const double forwardRadialDot = glm::dot(radialUpUnit, columnForwardUnit);
        const double projectionAmplitude = std::hypot(forwardRadialDot, upRadialDot);
        const bool columnCanHitPlanet = projectionAmplitude > horizonDipSine;
        const double nadirCenterAngleRadians = columnCanHitPlanet ? std::atan2(-upRadialDot, -forwardRadialDot) : 0.0;
        const double groundHalfArcAngleRadians =
            columnCanHitPlanet ? std::acos(std::clamp(horizonDipSine / projectionAmplitude, -1.0, 1.0)) : 0.0;

        double localLuminanceSum = 0.0;
        double localWeightSum = 0.0;
        for (int bandIndex = 0; bandIndex < verticalMeteringBandCount; ++bandIndex) {
            const double bandStartAngleRadians =
                -maximumVerticalAngleRadians + static_cast<double>(bandIndex) * bandStepAngleRadians;
            const double bandEndAngleRadians = bandStartAngleRadians + bandStepAngleRadians;
            const double bandTotalWeight = integrateAngularMeteringWeight(
                horizontalNormalized, bandStartAngleRadians, bandEndAngleRadians, maximumVerticalAngleRadians);
            if (!(bandTotalWeight > 0.0)) {
                continue;
            }
            double groundStartAngleRadians = 0.0;
            double groundEndAngleRadians = 0.0;
            double groundWeight = 0.0;
            if (columnCanHitPlanet && intersectVerticalBandWithGroundArc(
                                          bandStartAngleRadians, bandEndAngleRadians, nadirCenterAngleRadians,
                                          groundHalfArcAngleRadians, groundStartAngleRadians, groundEndAngleRadians)) {
                groundWeight = integrateAngularMeteringWeight(horizontalNormalized, groundStartAngleRadians,
                                                              groundEndAngleRadians, maximumVerticalAngleRadians);
                if (groundWeight > 0.0) {
                    const double groundCenterAngleRadians = 0.5 * (groundStartAngleRadians + groundEndAngleRadians);
                    const glm::dvec3 groundRayUnit =
                        glm::normalize(columnForwardUnit * std::cos(groundCenterAngleRadians) +
                                       columnUpUnit * std::sin(groundCenterAngleRadians));
                    localLuminanceSum +=
                        groundWeight * evaluateSurfaceExposureGroundRayLuminance(
                                           explorer, *relief, observerFromCenter, observerRadiusMeters,
                                           planetRadiusMeters, referenceGroundElevationMeters,
                                           referenceSphereRadiusMeters, sunDirectionUnit, solarIrradianceScale,
                                           atmosphereProbe, options, groundRayUnit, localTriangleHint);
                }
            }
            const double skyWeight = std::max(0.0, bandTotalWeight - groundWeight);
            if (skyWeight > 0.0) {
                localLuminanceSum += skyWeight * atmosphereProbe.meteredSkyLuminance;
            }
            localWeightSum += groundWeight + skyWeight;
        }
        columnLuminanceSums[columnSlot] = localLuminanceSum;
        columnWeightSums[columnSlot] = localWeightSum;
    };

    const auto evaluateAllColumnsSerially = [&]() noexcept {
        for (std::size_t columnSlot = 0U; columnSlot < static_cast<std::size_t>(horizontalMeteringColumnCount);
             ++columnSlot) {
            evaluateMeteringColumn(columnSlot);
        }
    };
    if (workQueue != nullptr) {
        workQueue->runBatch(static_cast<std::size_t>(horizontalMeteringColumnCount), evaluateMeteringColumn);
    } else {
        evaluateAllColumnsSerially();
    }

    double weightedLuminanceSum = 0.0;
    double totalWeight = 0.0;
    for (std::size_t columnSlot = 0U; columnSlot < static_cast<std::size_t>(horizontalMeteringColumnCount);
         ++columnSlot) {
        weightedLuminanceSum += columnLuminanceSums[columnSlot];
        totalWeight += columnWeightSums[columnSlot];
    }
    const double meteredLinearLuminance = totalWeight > 0.0 ? (weightedLuminanceSum / totalWeight) : 0.0;
    maximumExposureScaleOut = atmosphereProbe.maximumCameraExposureScale;
    return computePhysicalAutoExposureScale(meteredLinearLuminance, atmosphereProbe.maximumCameraExposureScale);
}

} // namespace

float evaluatePlanetSurfaceCameraExposure(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceExplorerView& view,
                                          const glm::dvec3& viewUp, double planetRadiusMeters,
                                          float tangentHalfFieldOfView, float aspectRatio,
                                          const SpaceSkyLayout& skyLayout,
                                          const engine::surfaceExplorer::SurfaceRelief* relief,
                                          const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue) {
    float unusedMaximumExposureScale = nominalCameraExposureScale;
    return evaluatePlanetSurfaceCameraExposureInternal(explorer, view, viewUp, planetRadiusMeters,
                                                       tangentHalfFieldOfView, aspectRatio, skyLayout, relief, options,
                                                       workQueue, unusedMaximumExposureScale);
}

float resolveAdaptedPlanetSurfaceCameraExposure(
    CameraExposureAdaptationState& adaptationState, detail::CachedSurfaceExposureMetering& cachedMetering,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double planetRadiusMeters, float tangentHalfFieldOfView, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, double frameDeltaSeconds, float& targetExposureScaleOut,
    core::WorkQueue* workQueue) {
    const glm::dvec3 observerFromCenter = view.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double observerRadiusMeters = glm::length(observerFromCenter);
    const glm::dvec3 observerWorldPositionMeters =
        observerRadiusMeters > 0.0
            ? engine::surfaceExplorer::surfaceDirectionToWorld(explorer, observerFromCenter / observerRadiusMeters) *
                  observerRadiusMeters
            : glm::dvec3{0.0, 0.0, 0.0};

    const detail::CachedSurfaceExposureMetering currentKey = detail::captureExposureMeteringKey(
        adaptationState, explorer, view, viewUp, observerWorldPositionMeters, planetRadiusMeters,
        tangentHalfFieldOfView, aspectRatio, skyLayout, relief, options);
    float maximumExposureScale = nominalCameraExposureScale;
    if (adaptationState.initialized && frameDeltaSeconds > 0.0 &&
        detail::canReuseCachedSurfaceExposure(cachedMetering, currentKey, frameDeltaSeconds)) {
        cachedMetering.elapsedSinceMeterSeconds += frameDeltaSeconds;
        targetExposureScaleOut = cachedMetering.targetExposureScale;
        maximumExposureScale = cachedMetering.maximumExposureScale;
    } else {
        targetExposureScaleOut = evaluatePlanetSurfaceCameraExposureInternal(
            explorer, view, viewUp, planetRadiusMeters, tangentHalfFieldOfView, aspectRatio, skyLayout, relief, options,
            workQueue, maximumExposureScale);
        cachedMetering = currentKey;
        cachedMetering.targetExposureScale = targetExposureScaleOut;
        cachedMetering.maximumExposureScale = maximumExposureScale;
    }
    const std::uint64_t sourceRunIdentity = relief != nullptr ? relief->sourceRunIdentity : 0U;
    const std::uint64_t sourceMatterRevision = relief != nullptr ? relief->sourceMatterRevision : 0U;
    return advanceAdaptedCameraExposureScale(adaptationState, targetExposureScaleOut, frameDeltaSeconds,
                                             sourceRunIdentity, sourceMatterRevision, observerWorldPositionMeters, true,
                                             defaultCameraExposureAdaptationTimeConstantSeconds, maximumExposureScale);
}

} // namespace derivean::render::world
