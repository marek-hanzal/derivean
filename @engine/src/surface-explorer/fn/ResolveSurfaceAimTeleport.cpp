#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"

#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double minimumRayDistanceMeters = 4.0;
constexpr double maximumRayMarchSpanMeters = 250'000.0;
constexpr double outerReliefEnvelopeFloorMeters = 25'000.0;
constexpr double maximumRayStepMeters = 2'500.0;
constexpr int maximumRayMarchSteps = 360;
constexpr int bisectionIterationCount = 6;

struct RayMarchSample {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double rayElevationMeters = 0.0;
    double surfaceElevationMeters = 0.0;
};

[[nodiscard]] bool intersectOuterReliefSphere(double radiusMeters, double eyeElevationMeters, double outerReliefMeters,
                                              double radialProjection, double& nearDistanceMetersOut,
                                              double& farDistanceMetersOut) noexcept {
    const double linearCoefficient = (radiusMeters + eyeElevationMeters) * radialProjection;
    const double constantTerm =
        (eyeElevationMeters - outerReliefMeters) * (2.0 * radiusMeters + eyeElevationMeters + outerReliefMeters);
    const double discriminant = linearCoefficient * linearCoefficient - constantTerm;
    if (!std::isfinite(discriminant) || discriminant < 0.0) {
        return false;
    }
    const double squareRootDiscriminant = std::sqrt(discriminant);
    if (linearCoefficient >= 0.0) {
        nearDistanceMetersOut = -linearCoefficient - squareRootDiscriminant;
        const double denominator = linearCoefficient + squareRootDiscriminant;
        farDistanceMetersOut = denominator > 0.0 ? (-constantTerm / denominator) : 0.0;
    } else {
        farDistanceMetersOut = -linearCoefficient + squareRootDiscriminant;
        nearDistanceMetersOut = constantTerm / farDistanceMetersOut;
    }
    return std::isfinite(nearDistanceMetersOut) && std::isfinite(farDistanceMetersOut) &&
           farDistanceMetersOut > minimumRayDistanceMeters;
}

[[nodiscard]] double sampleRaySupportElevationMeters(const SurfaceRelief* relief, glm::dvec3 unitDirection,
                                                     std::uint32_t& hintTriangleIndexInOut,
                                                     double* solidBedElevationMetersOut = nullptr) noexcept {
    if (relief == nullptr) {
        if (solidBedElevationMetersOut != nullptr) {
            *solidBedElevationMetersOut = 0.0;
        }
        return 0.0;
    }
    double continuousElevationMeters = 0.0;
    const SurfaceMaterialSample sample = sampleSurfaceReliefWithHint(
        *relief, unitDirection, hintTriangleIndexInOut, &continuousElevationMeters, nullptr, nullptr, true);
    const auto& ocean = sample.oceanSurfaceDecomposition;
    if (solidBedElevationMetersOut != nullptr) {
        const double bedMeters = ocean.hasWater ? ocean.solidBedElevationMeters : continuousElevationMeters;
        *solidBedElevationMetersOut = std::isfinite(bedMeters) ? bedMeters : 0.0;
    }
    double supportMeters = continuousElevationMeters;
    if (ocean.hasWater && std::isfinite(ocean.waterSurfaceReferenceElevationMeters)) {
        supportMeters = std::max(supportMeters, ocean.waterSurfaceReferenceElevationMeters);
    }
    return std::isfinite(supportMeters) ? supportMeters : 0.0;
}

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
    const double outerReliefMeters =
        std::max(outerReliefEnvelopeFloorMeters, maximumReliefElevationMeters(relief) + 500.0);
    if (!std::isfinite(eyeRadialMeters) || !(eyeRadialMeters > 0.0) ||
        !intersectOuterReliefSphere(radiusMeters, eyeElevationMeters, outerReliefMeters, radialProjection,
                                    nearDistanceMeters, farDistanceMeters)) {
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
                sampleRaySupportElevationMeters(relief, unitDirection, hintTriangleIndex)};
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
        const double minimumStepMeters =
            std::clamp(0.03 * (currentDistanceMeters - startDistanceMeters), 2.0, maximumRayStepMeters);
        previousDistanceMeters = currentDistanceMeters;
        currentDistanceMeters =
            std::min(endDistanceMeters, currentDistanceMeters + std::clamp(0.25 * clearanceMeters, minimumStepMeters,
                                                                           maximumRayStepMeters));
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

    double solidBedMeters = 0.0;
    const double sampledSupportMeters =
        sampleRaySupportElevationMeters(relief, hitSample.unitDirection, hintTriangleIndex, &solidBedMeters);
    return finalizeSurfaceAimTeleportDestination(explorer, relief, radiusMeters, hitSample.unitDirection,
                                                 sampledSupportMeters, solidBedMeters, highDistanceMeters,
                                                 hintTriangleIndex);
}

} // namespace derivean::engine::surfaceExplorer
