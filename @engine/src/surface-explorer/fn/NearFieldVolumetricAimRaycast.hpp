#pragma once

#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/ResolveVolumetricAimLanding.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double nearFieldVolumetricMinimumRayDistanceMeters = 0.5;
inline constexpr double nearFieldVolumetricMaximumRayDistanceMeters =
    surfaceVolumetricTerrain::volumetricTerrainCutoffRadiusMeters;
inline constexpr double nearFieldVolumetricFineRangeMeters = 160.0;
inline constexpr int nearFieldVolumetricMaximumRaySteps = 480;
inline constexpr int nearFieldVolumetricBisectionIterations = 8;

struct NearFieldVolumetricAimHit {
    glm::dvec3 hitDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 walkTargetDirectionUnit{0.0, 1.0, 0.0};
    double hitSurfaceElevationMeters = 0.0;
    double walkTargetFeetElevationMeters = 0.0;
    double rayHitDistanceMeters = 0.0;
};

[[nodiscard]] inline std::optional<NearFieldVolumetricAimHit> resolveNearFieldVolumetricAimHit(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec3 eyeRadialUnit,
    glm::dvec3 lookWorldUnit, double eyeElevationMeters, double nearStartDistanceMeters, double nearEndDistanceMeters,
    bool* blockedWithoutValidLandingOut = nullptr,
    double reliefCeilingElevationMeters = std::numeric_limits<double>::infinity(),
    double* reachedDistanceMetersOut = nullptr) noexcept {
    if (blockedWithoutValidLandingOut != nullptr) {
        *blockedWithoutValidLandingOut = false;
    }
    if (reachedDistanceMetersOut != nullptr) {
        *reachedDistanceMetersOut = nearStartDistanceMeters;
    }
    if (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
        !(nearEndDistanceMeters >= nearStartDistanceMeters)) {
        return std::nullopt;
    }

    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    const double eyeRadialMeters = radiusMeters + eyeElevationMeters;
    const double radialProjection = glm::dot(eyeRadialUnit, lookWorldUnit);
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;

    const auto evaluateRayPoint = [&](double distanceMeters) noexcept -> NearFieldVolumetricRaySample {
        const double deltaRadiusSquared = eyeElevationMeters * (2.0 * radiusMeters + eyeElevationMeters) +
                                          2.0 * distanceMeters * eyeRadialMeters * radialProjection +
                                          distanceMeters * distanceMeters;
        const double radialLengthMeters = std::sqrt(std::max(0.0, radiusMeters * radiusMeters + deltaRadiusSquared));
        const glm::dvec3 unitDirection =
            glm::normalize(eyeRadialUnit * eyeRadialMeters + lookWorldUnit * distanceMeters);
        const double projectionUp = glm::dot(unitDirection, explorer.up);
        if (!std::isfinite(projectionUp) || projectionUp <= 0.1) {
            return {};
        }
        const double rayElevationMeters = deltaRadiusSquared / (radialLengthMeters + radiusMeters);
        const glm::dvec2 chartPositionMeters{
            radiusMeters * (glm::dot(unitDirection, explorer.east) / projectionUp),
            radiusMeters * (glm::dot(unitDirection, explorer.south) / projectionUp),
        };
        const glm::dvec3 chartPointMeters{chartPositionMeters.x, rayElevationMeters, chartPositionMeters.y};
        const surfaceVolumetricTerrain::VolumetricTerrainColumnContext column = sampleVolumetricColumnWithSlopeGradient(
            explorer, planetary, radiusMeters, chartPositionMeters, triangleHint, &relief);
        bool hitOpenWater = false;
        const double signedDistanceMeters =
            evaluateCombinedVolumetricAimSignedDistanceMeters(column, chartPointMeters, &hitOpenWater);
        return NearFieldVolumetricRaySample{
            .unitDirection = unitDirection,
            .chartPointMeters = chartPointMeters,
            .column = column,
            .signedDistanceMeters = signedDistanceMeters,
            .hitOpenWaterSurface = hitOpenWater,
            .valid = std::isfinite(signedDistanceMeters),
        };
    };

    const NearFieldVolumetricRaySample originSample = evaluateRayPoint(0.0);
    bool leftInitialSolid = originSample.valid && originSample.signedDistanceMeters > 0.0;
    double firstAirDistanceMeters = leftInitialSolid ? 0.0 : nearEndDistanceMeters;

    double previousDistanceMeters =
        nearStartDistanceMeters > nearFieldVolumetricMinimumRayDistanceMeters ? nearStartDistanceMeters : 0.0;
    double currentDistanceMeters = nearStartDistanceMeters;
    bool hitFound = false;
    NearFieldVolumetricRaySample hitSample{};

    for (int stepIndex = 0; stepIndex < nearFieldVolumetricMaximumRaySteps; ++stepIndex) {
        const NearFieldVolumetricRaySample sample = evaluateRayPoint(currentDistanceMeters);
        if (!sample.valid) {
            if (reachedDistanceMetersOut != nullptr) {
                *reachedDistanceMetersOut = previousDistanceMeters;
            }
            return std::nullopt;
        }
        if (sample.signedDistanceMeters <= 0.0) {
            if (!leftInitialSolid) {
                if (currentDistanceMeters >= nearEndDistanceMeters) {
                    break;
                }
                previousDistanceMeters = currentDistanceMeters;
                currentDistanceMeters = std::min(nearEndDistanceMeters, currentDistanceMeters + 0.25);
                continue;
            }
            hitFound = true;
            hitSample = sample;
            break;
        }
        if (!leftInitialSolid) {
            leftInitialSolid = true;
            firstAirDistanceMeters = currentDistanceMeters;
        }
        if (currentDistanceMeters >= nearEndDistanceMeters) {
            break;
        }
        if (radialProjection >= 0.0 && sample.chartPointMeters.y > reliefCeilingElevationMeters &&
            sample.signedDistanceMeters > 64.0) {
            break;
        }
        const bool withinFineRange = currentDistanceMeters <= nearFieldVolumetricFineRangeMeters;
        const double minimumCloseStepMeters = withinFineRange ? 0.25 : 0.75;
        const double maximumLongStepMeters = withinFineRange ? 8.0 : 32.0;
        const double stepMeters = sample.signedDistanceMeters <= 12.0
                                      ? std::clamp(0.35 * sample.signedDistanceMeters, minimumCloseStepMeters, 2.0)
                                      : std::clamp(0.45 * sample.signedDistanceMeters, 2.0, maximumLongStepMeters);
        previousDistanceMeters = currentDistanceMeters;
        currentDistanceMeters = std::min(nearEndDistanceMeters, currentDistanceMeters + stepMeters);
    }
    if (reachedDistanceMetersOut != nullptr) {
        *reachedDistanceMetersOut = currentDistanceMeters;
    }
    if (!leftInitialSolid) {
        if (blockedWithoutValidLandingOut != nullptr) {
            *blockedWithoutValidLandingOut = true;
        }
        return std::nullopt;
    }
    if (!hitFound) {
        return std::nullopt;
    }

    double lowDistanceMeters = previousDistanceMeters;
    double highDistanceMeters = currentDistanceMeters;
    for (int iteration = 0; iteration < nearFieldVolumetricBisectionIterations; ++iteration) {
        const double middleDistanceMeters = 0.5 * (lowDistanceMeters + highDistanceMeters);
        const NearFieldVolumetricRaySample middleSample = evaluateRayPoint(middleDistanceMeters);
        if (!middleSample.valid) {
            break;
        }
        if (middleSample.signedDistanceMeters <= 0.0) {
            highDistanceMeters = middleDistanceMeters;
            hitSample = middleSample;
        } else {
            lowDistanceMeters = middleDistanceMeters;
        }
    }

    if (explorer.flying) {
        return NearFieldVolumetricAimHit{
            .hitDirectionUnit = hitSample.unitDirection,
            .walkTargetDirectionUnit = hitSample.unitDirection,
            .hitSurfaceElevationMeters = hitSample.chartPointMeters.y,
            .walkTargetFeetElevationMeters = hitSample.chartPointMeters.y + nearFieldVolumetricWalkClearanceMeters,
            .rayHitDistanceMeters = highDistanceMeters,
        };
    }

    const double safeAirDistanceMeters =
        std::max({0.25, firstAirDistanceMeters, lowDistanceMeters - nearFieldVolumetricCliffBackoffMeters});
    const NearFieldVolumetricRaySample fallbackAirSample = evaluateRayPoint(safeAirDistanceMeters);
    const ResolvedVolumetricWalkLanding landing = resolveVolumetricAimWalkLanding(
        explorer, planetary, radiusMeters, lookWorldUnit, hitSample, fallbackAirSample, triangleHint, &relief);
    if (!landing.valid) {
        // Steep peaks, sharp ridge walls, or craggy ledges where exact capsule backoff fails still teleport safely
        // onto open air directly above the hit surface rather than silently dropping a visible Shift+Click target.
        const glm::dvec2 hitChartMeters{hitSample.chartPointMeters.x, hitSample.chartPointMeters.z};
        double safeFeetElevationMeters = hitSample.chartPointMeters.y + nearFieldVolumetricWalkClearanceMeters;
        if (const auto footprintTopMeters =
                evaluateVolumetricFootprintMaximumElevationMeters(explorer, relief, radiusMeters, hitChartMeters)) {
            safeFeetElevationMeters =
                std::max(safeFeetElevationMeters, *footprintTopMeters + nearFieldVolumetricWalkClearanceMeters);
        } else if (const auto columnTopMeters = evaluateVolumetricColumnTopSurfaceElevationMeters(
                       explorer, relief, radiusMeters, hitChartMeters, triangleHint)) {
            safeFeetElevationMeters =
                std::max(safeFeetElevationMeters, *columnTopMeters + nearFieldVolumetricWalkClearanceMeters);
        }
        return NearFieldVolumetricAimHit{
            .hitDirectionUnit = hitSample.unitDirection,
            .walkTargetDirectionUnit = hitSample.unitDirection,
            .hitSurfaceElevationMeters = hitSample.chartPointMeters.y,
            .walkTargetFeetElevationMeters = safeFeetElevationMeters,
            .rayHitDistanceMeters = highDistanceMeters,
        };
    }
    return NearFieldVolumetricAimHit{
        .hitDirectionUnit = hitSample.unitDirection,
        .walkTargetDirectionUnit = landing.targetDirectionUnit,
        .hitSurfaceElevationMeters = hitSample.chartPointMeters.y,
        .walkTargetFeetElevationMeters = landing.targetFeetElevationMeters,
        .rayHitDistanceMeters = highDistanceMeters,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
