#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-tour-verifier/schema/ResolvedTourStopPose.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <string>

namespace derivean::application::planetTour::detail {

struct SolarTimeSolution {
    double localElapsedSeconds = 0.0;
    double solarElevationDegrees = 0.0;
    glm::dvec3 sunDirectionUnit{0.0, 1.0, 0.0};
};

struct SurfaceSiteMetrics {
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double groundElevationMeters = 0.0;
    double waterDepthMeters = 0.0;
    double localSlopeTangent = 0.0;
};

[[nodiscard]] inline glm::dvec3 toGlmDirection(const core::Vector3Double& vector) noexcept {
    return glm::normalize(glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ});
}

[[nodiscard]] inline core::Vector3Double toCoreDirection(const glm::dvec3& vector) noexcept {
    const glm::dvec3 unit = glm::normalize(vector);
    return core::Vector3Double{unit.x, unit.y, unit.z};
}

[[nodiscard]] inline glm::dvec3 computeEastTangent(const glm::dvec3& unitDirection) noexcept {
    const glm::dvec3 candidate = glm::cross(glm::dvec3{0.0, 1.0, 0.0}, unitDirection);
    const double length = glm::length(candidate);
    return length > 1.0e-6 ? (candidate / length) : glm::dvec3{1.0, 0.0, 0.0};
}

[[nodiscard]] inline double computeHorizontalYawTowardDirection(const glm::dvec3& observerUnit,
                                                                const glm::dvec3& targetWorldDirection) noexcept {
    const auto explorer = engine::surfaceExplorer::placeSurfaceExplorer(observerUnit);
    const glm::dvec3 projected = targetWorldDirection - observerUnit * glm::dot(targetWorldDirection, observerUnit);
    if (!(glm::length(projected) > 1.0e-9)) {
        return 0.0;
    }
    const glm::dvec3 horizontalUnit = glm::normalize(projected);
    return std::atan2(glm::dot(horizontalUnit, explorer.east), -glm::dot(horizontalUnit, explorer.south));
}

// Solves the exact future diurnal timestamp >= minimumElapsedSeconds matching target solar elevation, preserving
// strict forward causal clock monotonicity across all 10 stops within a single PlanetRun session.
[[nodiscard]] inline SolarTimeSolution solveMonotonicSolarTimeForSite(const simulation::time::SampleTime& sampleTime,
                                                                      std::uint64_t astronomySeed,
                                                                      const glm::dvec3& unitDirection,
                                                                      TourSolarLightingTarget target,
                                                                      double minimumElapsedSeconds) noexcept {
    constexpr double solarDaySeconds = 86'400.0;
    constexpr int diurnalSampleCount = 144;
    const glm::dvec3 normal = glm::normalize(unitDirection);
    const glm::dvec3 localEast = computeEastTangent(normal);
    const double baseDayOriginSeconds =
        std::floor(std::max(0.0, minimumElapsedSeconds) / solarDaySeconds) * solarDaySeconds;

    double bestScore = -std::numeric_limits<double>::infinity();
    SolarTimeSolution bestSolution{};
    for (int sampleIndex = 0; sampleIndex < diurnalSampleCount; ++sampleIndex) {
        const double diurnalOffsetSeconds =
            (static_cast<double>(sampleIndex) / static_cast<double>(diurnalSampleCount)) * solarDaySeconds;
        double candidateSeconds = baseDayOriginSeconds + diurnalOffsetSeconds;
        if (candidateSeconds < minimumElapsedSeconds) {
            candidateSeconds += solarDaySeconds;
        }
        const auto astronomy =
            engine::surfaceSession::evaluatePlanetSkyAstronomy(sampleTime, true, candidateSeconds, astronomySeed);
        const glm::dvec3 sunDirection = toGlmDirection(astronomy.planet.sunDirectionUnit);
        const double sineElevation = std::clamp(glm::dot(normal, sunDirection), -1.0, 1.0);
        const double eastComponent = glm::dot(localEast, sunDirection);

        double score = 0.0;
        switch (target) {
        case TourSolarLightingTarget::PolarMaximumSun:
        case TourSolarLightingTarget::Noon:
            score = sineElevation;
            break;
        case TourSolarLightingTarget::Morning:
            score = -std::abs(sineElevation - 0.56) - (eastComponent >= 0.0 ? 0.0 : 0.75);
            break;
        case TourSolarLightingTarget::GoldenHour:
            score = -std::abs(sineElevation - 0.24) - (eastComponent <= 0.0 ? 0.0 : 0.75);
            break;
        case TourSolarLightingTarget::DeepNight:
            score = -sineElevation;
            break;
        }
        if (score > bestScore) {
            bestScore = score;
            bestSolution.localElapsedSeconds = candidateSeconds;
            bestSolution.solarElevationDegrees = std::asin(sineElevation) * (180.0 / std::numbers::pi);
            bestSolution.sunDirectionUnit = sunDirection;
        }
    }
    return bestSolution;
}

[[nodiscard]] inline SurfaceSiteMetrics measureSurfaceSite(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                           double radiusMeters,
                                                           const glm::dvec3& unitDirection) noexcept {
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({unitDirection.x, unitDirection.y, unitDirection.z});
    auto explorer = engine::surfaceExplorer::placeSurfaceExplorer(unitDirection);
    const double centerElevationMeters =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);

    constexpr double slopeProbeMeters = 4.0;
    auto probeExplorer = explorer;
    probeExplorer.chartMeters = {slopeProbeMeters, 0.0};
    const double eastElevation =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(probeExplorer, radiusMeters, &relief);
    probeExplorer.chartMeters = {-slopeProbeMeters, 0.0};
    const double westElevation =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(probeExplorer, radiusMeters, &relief);
    probeExplorer.chartMeters = {0.0, slopeProbeMeters};
    const double southElevation =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(probeExplorer, radiusMeters, &relief);
    probeExplorer.chartMeters = {0.0, -slopeProbeMeters};
    const double northElevation =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(probeExplorer, radiusMeters, &relief);
    const double slopeEast = (eastElevation - westElevation) / (2.0 * slopeProbeMeters);
    const double slopeSouth = (southElevation - northElevation) / (2.0 * slopeProbeMeters);

    double waterDepthMeters = 0.0;
    if (relief.planetaryCells != nullptr) {
        std::uint32_t hintTriangle = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const auto sample = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(*relief.planetaryCells,
                                                                                    unitDirection, hintTriangle);
        if (sample.oceanSurfaceDecomposition.hasWater) {
            waterDepthMeters = sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters;
        }
    }
    return SurfaceSiteMetrics{
        .latitudeDegrees = geographic.latitudeDegrees,
        .longitudeDegrees = geographic.longitudeDegrees,
        .groundElevationMeters = centerElevationMeters,
        .waterDepthMeters = waterDepthMeters,
        .localSlopeTangent = std::hypot(slopeEast, slopeSouth),
    };
}

// Finds a nearby walkable terrace (slope <= maximumWalkableSlope) near an extreme landform peak so both scenic
// framing (looking back toward the peak) and live Jolt WALK probes stand on traversable terrain rather than sheer
// walls.
[[nodiscard]] inline glm::dvec3 findWalkableVantageNearFeature(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                               double radiusMeters, const glm::dvec3& featureDirection,
                                                               double minimumElevationMeters,
                                                               double maximumWalkableSlope) noexcept {
    const SurfaceSiteMetrics centerMetrics = measureSurfaceSite(relief, radiusMeters, featureDirection);
    if (centerMetrics.localSlopeTangent <= maximumWalkableSlope && centerMetrics.waterDepthMeters <= 0.0) {
        return glm::normalize(featureDirection);
    }

    const auto centerGeographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {featureDirection.x, featureDirection.y, featureDirection.z});
    glm::dvec3 bestDirection = glm::normalize(featureDirection);
    double bestScore = -std::numeric_limits<double>::infinity();

    constexpr std::array<double, 4U> ringRadiiDegrees{0.004, 0.009, 0.018, 0.032};
    constexpr int azimuthSampleCount = 16;
    for (const double ringRadiusDegrees : ringRadiiDegrees) {
        for (int azimuthIndex = 0; azimuthIndex < azimuthSampleCount; ++azimuthIndex) {
            const double angleRadians =
                (static_cast<double>(azimuthIndex) / static_cast<double>(azimuthSampleCount)) * 2.0 * std::numbers::pi;
            const double candidateLatitude =
                std::clamp(centerGeographic.latitudeDegrees + ringRadiusDegrees * std::cos(angleRadians), -89.0, 89.0);
            const double candidateLongitude =
                centerGeographic.longitudeDegrees + ringRadiusDegrees * std::sin(angleRadians);
            const glm::dvec3 candidateDirection = toGlmDirection(
                simulation::sphere::computeDirectionFromGeographicDegrees(candidateLatitude, candidateLongitude));
            const SurfaceSiteMetrics candidateMetrics = measureSurfaceSite(relief, radiusMeters, candidateDirection);
            if (candidateMetrics.waterDepthMeters > 0.0 ||
                candidateMetrics.groundElevationMeters < minimumElevationMeters) {
                continue;
            }
            const double slopePenalty = candidateMetrics.localSlopeTangent <= maximumWalkableSlope
                                            ? 0.0
                                            : (candidateMetrics.localSlopeTangent - maximumWalkableSlope) * 4000.0;
            const double score = candidateMetrics.groundElevationMeters - slopePenalty - ringRadiusDegrees * 4000.0;
            if (score > bestScore) {
                bestScore = score;
                bestDirection = candidateDirection;
            }
        }
    }
    return bestDirection;
}

} // namespace derivean::application::planetTour::detail
