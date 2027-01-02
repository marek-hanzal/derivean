#include "surface-occlusion/fn/EvaluateSurfaceOcclusionProbe.hpp"

#include "surface-occlusion/constant/SurfaceOcclusionConstants.hpp"
#include "surface-occlusion/fn/TraceSignedDistanceRay.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceOcclusion {
namespace {

constexpr double minimumHorizontalDirectionLength = 1.0e-6;

[[nodiscard]] double computeWakeExposureFromBlockerDistance(double blockerDistanceMeters, bool blocked) noexcept {
    if (!blocked) {
        return 1.0;
    }
    const double normalizedRecovery =
        1.0 - std::exp(-std::max(blockerDistanceMeters, 0.0) / windShadowRecoveryLengthMeters);
    return std::clamp(minimumLeewardWindRetentionFraction +
                          (1.0 - minimumLeewardWindRetentionFraction) * normalizedRecovery,
                      minimumLeewardWindRetentionFraction, 1.0);
}

[[nodiscard]] glm::dvec3 resolveHorizontalForwardUnit(glm::dvec3 observerForwardChartUnit) noexcept {
    const glm::dvec3 horizontal{observerForwardChartUnit.x, 0.0, observerForwardChartUnit.z};
    const double length = glm::length(horizontal);
    if (!std::isfinite(length) || length <= minimumHorizontalDirectionLength) {
        return {0.0, 0.0, -1.0};
    }
    return horizontal / length;
}

} // namespace

SurfaceOcclusionProbeResult evaluateSurfaceOcclusionProbe(const SignedDistanceFieldQuery& query,
                                                          glm::dvec3 observerPositionChartMeters,
                                                          glm::dvec3 observerForwardChartUnit,
                                                          glm::dvec3 prevailingWindChartMetersPerSecond) noexcept {
    SurfaceOcclusionProbeResult result{};
    const glm::dvec3 sanitizedWind =
        (std::isfinite(prevailingWindChartMetersPerSecond.x) && std::isfinite(prevailingWindChartMetersPerSecond.y) &&
         std::isfinite(prevailingWindChartMetersPerSecond.z))
            ? prevailingWindChartMetersPerSecond
            : glm::dvec3{0.0, 0.0, 0.0};
    const double windSpeedMetersPerSecond = glm::length(sanitizedWind);
    result.unoccludedWindVelocityChartMetersPerSecond = sanitizedWind;
    result.unoccludedWindSpeedMetersPerSecond = windSpeedMetersPerSecond;

    const glm::dvec3 forwardHorizontalUnit = resolveHorizontalForwardUnit(observerForwardChartUnit);
    const glm::dvec3 rightHorizontalUnit = glm::normalize(glm::cross(forwardHorizontalUnit, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 upUnit{0.0, 1.0, 0.0};

    // 1. Two upwind 3D signed-distance rays determine leeward wind shadowing behind walls, ridges, and overhangs.
    glm::dvec3 upwindHorizontalUnit = -forwardHorizontalUnit;
    if (windSpeedMetersPerSecond > minimumHorizontalDirectionLength) {
        const glm::dvec3 horizontalWind{sanitizedWind.x, 0.0, sanitizedWind.z};
        const double horizontalWindSpeed = glm::length(horizontalWind);
        if (horizontalWindSpeed > minimumHorizontalDirectionLength) {
            upwindHorizontalUnit = -(horizontalWind / horizontalWindSpeed);
        }
    }

    const SignedDistanceRayHit horizontalUpwindHit =
        traceSignedDistanceRay(query, observerPositionChartMeters, upwindHorizontalUnit, defaultUpwindProbeRangeMeters);
    const glm::dvec3 elevatedUpwindDirection =
        glm::normalize(upwindHorizontalUnit * std::cos(defaultUpwindElevatedProbePitchRadians) +
                       upUnit * std::sin(defaultUpwindElevatedProbePitchRadians));
    const SignedDistanceRayHit elevatedUpwindHit = traceSignedDistanceRay(
        query, observerPositionChartMeters, elevatedUpwindDirection, defaultUpwindProbeRangeMeters);

    const double horizontalExposure =
        computeWakeExposureFromBlockerDistance(horizontalUpwindHit.distanceMeters, horizontalUpwindHit.hit);
    const double elevatedExposure =
        computeWakeExposureFromBlockerDistance(elevatedUpwindHit.distanceMeters, elevatedUpwindHit.hit);
    result.upwindBlockerDistanceMeters = std::min(horizontalUpwindHit.distanceMeters, elevatedUpwindHit.distanceMeters);

    // 2. Six-direction local spatial probe (left, right, forward, backward, straight up, and elevated upwind sky).
    const glm::dvec3 diagonalSkyDirection = glm::normalize(upwindHorizontalUnit * 0.45 + upUnit * 0.893);
    const std::array<glm::dvec3, 6U> probeDirections{
        -rightHorizontalUnit, rightHorizontalUnit, forwardHorizontalUnit, -forwardHorizontalUnit, upUnit,
        diagonalSkyDirection,
    };
    const std::array<double, 6U> probeRanges{
        defaultEnclosureProbeRangeMeters, defaultEnclosureProbeRangeMeters, defaultEnclosureProbeRangeMeters,
        defaultEnclosureProbeRangeMeters, defaultOverheadProbeRangeMeters,  defaultOverheadProbeRangeMeters,
    };

    double clearanceSumMeters = 0.0;
    double enclosureWeightedSum = 0.0;
    double skyOpennessWeightedSum = 0.0;
    constexpr std::array<double, 6U> enclosureWeights{0.15, 0.15, 0.15, 0.15, 0.22, 0.18};
    constexpr std::array<double, 6U> skyWeights{0.10, 0.10, 0.10, 0.10, 0.35, 0.25};

    double zenithOverheadExposure = 1.0;
    double angledSkyExposure = 1.0;
    for (std::size_t probeIndex = 0U; probeIndex < probeDirections.size(); ++probeIndex) {
        const SignedDistanceRayHit probeHit = traceSignedDistanceRay(
            query, observerPositionChartMeters, probeDirections[probeIndex], probeRanges[probeIndex]);
        result.probeClearanceMeters[probeIndex] = probeHit.distanceMeters;
        clearanceSumMeters += probeHit.distanceMeters;

        const double normalizedOpenness =
            probeHit.hit ? std::clamp(probeHit.distanceMeters / enclosureProximityReferenceMeters, 0.0, 1.0) : 1.0;
        const double localEnclosure = 1.0 - normalizedOpenness;
        enclosureWeightedSum += localEnclosure * enclosureWeights[probeIndex];
        skyOpennessWeightedSum += normalizedOpenness * skyWeights[probeIndex];

        if (probeIndex == 4U) {
            result.overheadClearanceMeters = probeHit.distanceMeters;
            zenithOverheadExposure =
                probeHit.hit ? std::clamp(probeHit.distanceMeters / overheadDryShelterClearanceMeters, 0.0, 1.0) : 1.0;
        } else if (probeIndex == 5U) {
            angledSkyExposure =
                probeHit.hit ? std::clamp(probeHit.distanceMeters / overheadDryShelterClearanceMeters, 0.0, 1.0) : 1.0;
        }
    }

    result.overheadSkyExposureFraction = std::clamp(0.75 * zenithOverheadExposure + 0.25 * angledSkyExposure, 0.0, 1.0);
    result.skyOpennessFraction = std::clamp(skyOpennessWeightedSum, 0.0, 1.0);
    result.enclosureFraction = std::clamp(enclosureWeightedSum, 0.0, 1.0);
    result.estimatedEnclosureFreePathMeters = clearanceSumMeters / static_cast<double>(probeDirections.size());

    // Combine direct upwind wind-shadowing with enclosure ceiling attenuation so interiors calm naturally.
    const double directUpwindExposure = 0.65 * horizontalExposure + 0.35 * elevatedExposure;
    const double enclosureWindDamping =
        minimumLeewardWindRetentionFraction + (1.0 - minimumLeewardWindRetentionFraction) * result.skyOpennessFraction;
    result.upwindWindExposureFraction =
        std::clamp(std::min(directUpwindExposure, 0.55 * directUpwindExposure + 0.45 * enclosureWindDamping),
                   minimumLeewardWindRetentionFraction, 1.0);
    result.shelteredWindVelocityChartMetersPerSecond = sanitizedWind * result.upwindWindExposureFraction;
    result.shelteredWindSpeedMetersPerSecond = windSpeedMetersPerSecond * result.upwindWindExposureFraction;

    // Physical precipitation exposure blends zenith sky openness with wind-slanted upwind sky ray clearance.
    const double windDrivenSlantWeight = std::clamp(result.shelteredWindSpeedMetersPerSecond / 20.0, 0.0, 0.40);
    result.precipitationExposureFraction = std::clamp(
        (1.0 - windDrivenSlantWeight) * zenithOverheadExposure + windDrivenSlantWeight * angledSkyExposure, 0.0, 1.0);
    return result;
}

} // namespace derivean::engine::surfaceOcclusion
