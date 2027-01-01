#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SampleFarFieldAimSupportElevation.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double minimumRayDistanceMeters = 1.5;
constexpr double maximumRayMarchSpanMeters = 250'000.0;
constexpr double outerReliefEnvelopeFloorMeters = 25'000.0;
constexpr double archetypePeakEnvelopeMarginMeters = 3'000.0;
constexpr double minimumRayStepFloorMeters = 1.0;
constexpr double minimumRayStepRangeRatio = 0.004;
constexpr double minimumRayStepCeilingMeters = 200.0;
constexpr double closeReliefMaximumRayStepFloorMeters = 16.0;
constexpr double closeReliefMaximumRayStepRangeRatio = 0.015;
constexpr double closeReliefMaximumRayStepCeilingMeters = 320.0;
constexpr double highAltitudeMaximumRayStepMeters = 1'600.0;
constexpr double highAltitudeClearanceThresholdMeters = 3'000.0;
constexpr int maximumRayMarchSteps = 2'400;
constexpr int bisectionIterationCount = 10;

struct RayMarchSample {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double rayElevationMeters = 0.0;
    double surfaceElevationMeters = 0.0;
};

} // namespace

std::optional<SurfaceAimTeleportDestination> resolveSurfaceAimTeleport(const SurfaceExplorer& explorer,
                                                                       const SurfaceRelief* relief,
                                                                       double radiusMeters) noexcept {
    if (!std::isfinite(radiusMeters) || !(radiusMeters > 0.0)) {
        return std::nullopt;
    }
    const SurfaceExplorerView view = readSurfaceExplorerView(explorer, radiusMeters, relief);
    const glm::dvec3 eyeRadialUnit = glm::normalize(surfaceDirectionToWorld(explorer, view.radialUp));
    const glm::dvec3 lookWorldUnit = glm::normalize(surfaceDirectionToWorld(explorer, view.look));
    const double eyeElevationMeters =
        glm::dot(view.eyeMeters - projectSurfaceChart(explorer.chartMeters, radiusMeters), view.radialUp);
    const double eyeRadialMeters = radiusMeters + eyeElevationMeters;
    const double radialProjection = glm::dot(eyeRadialUnit, lookWorldUnit);
    double nearDistanceMeters = 0.0;
    double farDistanceMeters = 0.0;
    const double outerReliefMeters = std::max(outerReliefEnvelopeFloorMeters,
                                              maximumReliefElevationMeters(relief) + archetypePeakEnvelopeMarginMeters);
    if (!std::isfinite(eyeRadialMeters) || !(eyeRadialMeters > 0.0) ||
        !detail::intersectOuterReliefSphere(radiusMeters, eyeElevationMeters, outerReliefMeters, radialProjection,
                                            minimumRayDistanceMeters, nearDistanceMeters, farDistanceMeters)) {
        return std::nullopt;
    }

    const double startDistanceMeters = std::max(minimumRayDistanceMeters, nearDistanceMeters);
    const double endDistanceMeters = std::min(farDistanceMeters, startDistanceMeters + maximumRayMarchSpanMeters);
    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    const auto evaluateRaySample = [&](double distanceMeters) noexcept -> RayMarchSample {
        const double deltaRadiusSquared = eyeElevationMeters * (2.0 * radiusMeters + eyeElevationMeters) +
                                          2.0 * distanceMeters * eyeRadialMeters * radialProjection +
                                          distanceMeters * distanceMeters;
        const double radialLengthMeters = std::sqrt(std::max(0.0, radiusMeters * radiusMeters + deltaRadiusSquared));
        const glm::dvec3 unitDirection =
            glm::normalize(eyeRadialUnit * eyeRadialMeters + lookWorldUnit * distanceMeters);
        return {unitDirection, deltaRadiusSquared / (radialLengthMeters + radiusMeters),
                detail::sampleFarFieldAimSupportElevationMeters(relief, unitDirection, radiusMeters, distanceMeters,
                                                                hintTriangleIndex)};
    };

    double previousDistanceMeters = startDistanceMeters > minimumRayDistanceMeters ? startDistanceMeters : 0.0;
    double currentDistanceMeters = startDistanceMeters;
    bool hitFound = false;
    RayMarchSample hitSample{};
    for (int stepIndex = 0; stepIndex < maximumRayMarchSteps; ++stepIndex) {
        const RayMarchSample sample = evaluateRaySample(currentDistanceMeters);
        const double clearanceMeters = sample.rayElevationMeters - sample.surfaceElevationMeters;
        if (clearanceMeters <= 0.0) {
            hitFound = true;
            hitSample = sample;
            break;
        }
        if (currentDistanceMeters >= endDistanceMeters) {
            break;
        }
        const double minimumStepMeters = std::clamp(minimumRayStepRangeRatio * currentDistanceMeters,
                                                    minimumRayStepFloorMeters, minimumRayStepCeilingMeters);
        const double maximumStepMeters =
            clearanceMeters > highAltitudeClearanceThresholdMeters
                ? highAltitudeMaximumRayStepMeters
                : std::clamp(closeReliefMaximumRayStepRangeRatio * currentDistanceMeters,
                             closeReliefMaximumRayStepFloorMeters, closeReliefMaximumRayStepCeilingMeters);
        previousDistanceMeters = currentDistanceMeters;
        currentDistanceMeters = std::min(
            endDistanceMeters, currentDistanceMeters + std::clamp(0.25 * clearanceMeters, minimumStepMeters,
                                                                  std::max(minimumStepMeters, maximumStepMeters)));
    }
    if (!hitFound) {
        return std::nullopt;
    }

    double lowDistanceMeters = previousDistanceMeters;
    double highDistanceMeters = currentDistanceMeters;
    for (int iteration = 0; iteration < bisectionIterationCount; ++iteration) {
        const double middleDistanceMeters = 0.5 * (lowDistanceMeters + highDistanceMeters);
        const RayMarchSample middleSample = evaluateRaySample(middleDistanceMeters);
        if (middleSample.rayElevationMeters <= middleSample.surfaceElevationMeters) {
            highDistanceMeters = middleDistanceMeters;
            hitSample = middleSample;
        } else {
            lowDistanceMeters = middleDistanceMeters;
        }
    }

    return finalizeSurfaceAimTeleportDestination(explorer, relief, radiusMeters, hitSample.unitDirection,
                                                 hitSample.surfaceElevationMeters, highDistanceMeters);
}

} // namespace derivean::engine::surfaceExplorer
