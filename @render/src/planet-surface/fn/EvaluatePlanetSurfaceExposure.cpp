#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::render::world {
namespace {

constexpr int horizontalMeteringColumnCount = 9;
constexpr int verticalMeteringBandCount = 24;
constexpr double horizontalMeteringHalfSpan = 0.90;
constexpr double peripheralFieldOfViewMultiplier = 1.55;
constexpr double maximumVerticalMeteringHalfAngleRadians = 1.25;

// Computes exact nearest sphere intersection distance, safely clamping grazing tangency roundoff.
[[nodiscard]] double computeReferenceSphereHitDistanceMeters(const glm::dvec3& observerFromCenter,
                                                             const glm::dvec3& rayDirectionUnit,
                                                             double referenceSphereRadiusMeters) noexcept {
    const double projectedDistance = std::max(0.0, -glm::dot(observerFromCenter, rayDirectionUnit));
    const double closestApproachSquared =
        glm::dot(observerFromCenter, observerFromCenter) - projectedDistance * projectedDistance;
    const double discriminant =
        std::max(0.0, referenceSphereRadiusMeters * referenceSphereRadiusMeters - closestApproachSquared);
    return std::max(0.0, projectedDistance - std::sqrt(discriminant));
}

} // namespace

float evaluatePlanetSurfaceCameraExposure(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double planetRadiusMeters, float tangentHalfFieldOfView, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue) noexcept {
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
    static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, nadirWorldDirection, triangleHint,
                                                                           &referenceGroundElevationMeters,
                                                                           &nadirCascadeOptions, nullptr, true));
    const double referenceSphereRadiusMeters =
        std::min(planetRadiusMeters + referenceGroundElevationMeters, observerRadiusMeters - 0.05);
    const double radiusRatio = std::clamp(referenceSphereRadiusMeters / observerRadiusMeters, 0.0, 1.0);
    const double horizonDipSine = std::sqrt(std::max(0.0, 1.0 - radiusRatio * radiusRatio));

    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{skyLayout.sunDirectionAndIrradianceScale.x,
                                                                  skyLayout.sunDirectionAndIrradianceScale.y,
                                                                  skyLayout.sunDirectionAndIrradianceScale.z});
    const double solarIrradianceScale = std::max(0.0, static_cast<double>(skyLayout.sunDirectionAndIrradianceScale.w));

    // Include atmospheric lower-boundary thermal underglow in sky metering so incandescent magma-ocean skies
    // (T > 550 K) stop down smoothly without clipping to white; strictly 0.0 for cold or airless worlds.
    double atmosphericSkyThermalLuminance = 0.0;
    if (options.daylightEnabled && options.surfaceAtmosphericPressureScale > 0.0f) {
        const auto resolvedOptics =
            resolveAtmosphericOpticalUniforms(options.surfaceAtmosphericPressureScale, options.atmosphericOptics);
        const glm::vec3 lowerThermalRadiance =
            glm::max(glm::vec3(resolvedOptics.lowerBoundaryThermalRadianceAndFogExtinction), glm::vec3{0.0f});
        if (std::max({lowerThermalRadiance.x, lowerThermalRadiance.y, lowerThermalRadiance.z}) > 1.0e-5f) {
            const glm::vec3 rayleigh =
                glm::max(glm::vec3(resolvedOptics.rayleighOpticalDepthAndMieAsymmetry), glm::vec3{0.0f});
            const glm::vec3 mie =
                glm::max(glm::vec3(resolvedOptics.mieOpticalDepthAndMultiScatterWeight), glm::vec3{0.0f});
            const glm::vec3 absorption =
                glm::max(glm::vec3(resolvedOptics.absorptionOpticalDepthAndSkyIrradianceBoost), glm::vec3{0.0f});
            const glm::vec3 extinction = rayleigh + mie + absorption;
            const glm::vec3 singleScatterAlbedo = (rayleigh + mie) / glm::max(extinction, glm::vec3{1.0e-6f});
            const double meanExtinction = (static_cast<double>(extinction.x) + static_cast<double>(extinction.y) +
                                           static_cast<double>(extinction.z)) /
                                          3.0;
            const double skyScatteringOpacity = 1.0 - std::exp(-meanExtinction);
            atmosphericSkyThermalLuminance =
                0.45 * skyScatteringOpacity * computeRec709LinearLuminance(lowerThermalRadiance * singleScatterAlbedo);
        }
    }
    const double meteredSkyLuminance = backgroundSpaceSkyLuminance + atmosphericSkyThermalLuminance;

    const double halfFieldOfViewRadians = std::atan(static_cast<double>(tangentHalfFieldOfView));
    const double maximumVerticalAngleRadians =
        std::min(halfFieldOfViewRadians * peripheralFieldOfViewMultiplier, maximumVerticalMeteringHalfAngleRadians);
    const double bandStepAngleRadians =
        (2.0 * maximumVerticalAngleRadians) / static_cast<double>(verticalMeteringBandCount);
    const glm::dvec3 columnUpUnit = glm::normalize(viewUp);
    const double upRadialDot = glm::dot(radialUpUnit, columnUpUnit);

    const auto evaluateGroundRayLuminance = [&](const glm::dvec3& localRay, std::uint32_t& localTriangleHint) noexcept {
        double hitDistanceMeters =
            computeReferenceSphereHitDistanceMeters(observerFromCenter, localRay, referenceSphereRadiusMeters);
        glm::dvec3 hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, glm::normalize(observerFromCenter + localRay * hitDistanceMeters));
        double sampledElevationMeters = referenceGroundElevationMeters;
        engine::regionalCrustCascade::RegionalCascadeSamplingOptions rayCascadeOptions{
            .anchorDistanceMeters = std::max(0.0, hitDistanceMeters),
            .forceAuthoritativeStageB = false,
            .allowNonBlockingVisualFallback = true,
        };
        auto sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
            *relief, hitWorldDirection, localTriangleHint, &sampledElevationMeters, &rayCascadeOptions);
        const double refinedRadiusMeters =
            std::min(planetRadiusMeters + sampledElevationMeters, observerRadiusMeters - 0.05);
        if (std::abs(refinedRadiusMeters - referenceSphereRadiusMeters) > 2.0 &&
            intersectOriginCenteredSphere(observerFromCenter, localRay, refinedRadiusMeters, hitDistanceMeters)) {
            hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
                explorer, glm::normalize(observerFromCenter + localRay * hitDistanceMeters));
            rayCascadeOptions.anchorDistanceMeters = std::max(0.0, hitDistanceMeters);
            sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, hitWorldDirection, localTriangleHint,
                                                                          &sampledElevationMeters, &rayCascadeOptions);
        }

        const double renderedTemperatureKelvin = static_cast<double>(sample.surfaceTemperatureKelvin);

        const double sunCosine = std::max(0.0, glm::dot(hitWorldDirection, sunDirectionUnit));
        const double reflectedIrradiance =
            options.daylightEnabled ? (0.036 + 1.15 * sunCosine * solarIrradianceScale) : 0.036;
        const double reflectedLuminance = computeRec709LinearLuminance(sample.matteAlbedoRgb) * reflectedIrradiance;
        const double emissionLuminance = computePhysicalBlackbodyLinearLuminance(renderedTemperatureKelvin);
        return reflectedLuminance + emissionLuminance;
    };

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
                    localLuminanceSum += groundWeight * evaluateGroundRayLuminance(groundRayUnit, localTriangleHint);
                }
            }

            const double skyWeight = std::max(0.0, bandTotalWeight - groundWeight);
            if (skyWeight > 0.0) {
                localLuminanceSum += skyWeight * meteredSkyLuminance;
            }
            localWeightSum += groundWeight + skyWeight;
        }
        columnLuminanceSums[columnSlot] = localLuminanceSum;
        columnWeightSums[columnSlot] = localWeightSum;
    };

    if (workQueue != nullptr) {
        workQueue->runBatch(static_cast<std::size_t>(horizontalMeteringColumnCount), evaluateMeteringColumn);
    } else {
        for (std::size_t columnSlot = 0U; columnSlot < static_cast<std::size_t>(horizontalMeteringColumnCount);
             ++columnSlot) {
            evaluateMeteringColumn(columnSlot);
        }
    }

    double weightedLuminanceSum = 0.0;
    double totalWeight = 0.0;
    for (std::size_t columnSlot = 0U; columnSlot < static_cast<std::size_t>(horizontalMeteringColumnCount);
         ++columnSlot) {
        weightedLuminanceSum += columnLuminanceSums[columnSlot];
        totalWeight += columnWeightSums[columnSlot];
    }

    const double meteredLinearLuminance = totalWeight > 0.0 ? (weightedLuminanceSum / totalWeight) : 0.0;
    return computePhysicalAutoExposureScale(meteredLinearLuminance);
}

float resolveAdaptedPlanetSurfaceCameraExposure(
    CameraExposureAdaptationState& adaptationState, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, const glm::dvec3& viewUp, double planetRadiusMeters,
    float tangentHalfFieldOfView, float aspectRatio, const SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief* relief, const PlanetSurfaceDrawOptions& options,
    double frameDeltaSeconds, float& targetExposureScaleOut, core::WorkQueue* workQueue) noexcept {
    targetExposureScaleOut =
        evaluatePlanetSurfaceCameraExposure(explorer, view, viewUp, planetRadiusMeters, tangentHalfFieldOfView,
                                            aspectRatio, skyLayout, relief, options, workQueue);
    const glm::dvec3 observerFromCenter = view.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double observerRadiusMeters = glm::length(observerFromCenter);
    const glm::dvec3 observerWorldPositionMeters =
        observerRadiusMeters > 0.0
            ? engine::surfaceExplorer::surfaceDirectionToWorld(explorer, observerFromCenter / observerRadiusMeters) *
                  observerRadiusMeters
            : glm::dvec3{0.0, 0.0, 0.0};
    const std::uint64_t sourceRunIdentity = relief != nullptr ? relief->sourceRunIdentity : 0U;
    const std::uint64_t sourceMatterRevision = relief != nullptr ? relief->sourceMatterRevision : 0U;
    return advanceAdaptedCameraExposureScale(adaptationState, targetExposureScaleOut, frameDeltaSeconds,
                                             sourceRunIdentity, sourceMatterRevision, observerWorldPositionMeters,
                                             options.daylightEnabled);
}

} // namespace derivean::render::world
