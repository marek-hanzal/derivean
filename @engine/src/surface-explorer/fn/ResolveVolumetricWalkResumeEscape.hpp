#pragma once

#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Resolves FLY -> WALK resume when the player's feet or head start embedded inside solid volumetric rock (sdf <= 0):
// gently marches along the upward/SDF gradient up to 12 m in 0.25 m steps until both feet and head clear rock (> 0.05).
inline bool resolveVolumetricWalkResumeEscape(SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                              double radiusMeters, double& feetElevationMetersInOut) noexcept {
    if (!relief.planetaryCells) {
        return false;
    }
    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const auto sampleSignedDistanceAt = [&](glm::dvec2 chartMeters, double elevationMeters) noexcept -> double {
        const auto column = sampleVolumetricColumnWithSlopeGradient(explorer, planetary, radiusMeters, chartMeters,
                                                                    triangleHint, &relief);
        return surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
            column, {chartMeters.x, elevationMeters, chartMeters.y});
    };

    const double playerHeightMeters = static_cast<double>(surfacePlayerHeightMeters);
    const double initialFeetDistance = sampleSignedDistanceAt(explorer.chartMeters, feetElevationMetersInOut);
    const double initialHeadDistance =
        sampleSignedDistanceAt(explorer.chartMeters, feetElevationMetersInOut + playerHeightMeters);
    if (initialFeetDistance > 0.0 && initialHeadDistance > 0.0) {
        return false;
    }

    constexpr int maximumEscapeSteps = 48;
    constexpr double escapeStepMeters = 0.25;
    constexpr double targetClearanceMeters = 0.05;
    constexpr double gradientDeltaMeters = 0.25;

    glm::dvec2 candidateChartMeters = explorer.chartMeters;
    double candidateFeetElevationMeters = feetElevationMetersInOut;
    bool escaped = false;
    for (int stepIndex = 0; stepIndex < maximumEscapeSteps; ++stepIndex) {
        const double feetDistance = sampleSignedDistanceAt(candidateChartMeters, candidateFeetElevationMeters);
        const double headDistance =
            sampleSignedDistanceAt(candidateChartMeters, candidateFeetElevationMeters + playerHeightMeters);
        if (feetDistance > targetClearanceMeters && headDistance > targetClearanceMeters) {
            escaped = true;
            break;
        }
        const double probeElevationMeters = feetDistance <= headDistance
                                                ? candidateFeetElevationMeters
                                                : (candidateFeetElevationMeters + playerHeightMeters);
        const glm::dvec3 gradient{
            sampleSignedDistanceAt({candidateChartMeters.x + gradientDeltaMeters, candidateChartMeters.y},
                                   probeElevationMeters) -
                sampleSignedDistanceAt({candidateChartMeters.x - gradientDeltaMeters, candidateChartMeters.y},
                                       probeElevationMeters),
            sampleSignedDistanceAt(candidateChartMeters, probeElevationMeters + gradientDeltaMeters) -
                sampleSignedDistanceAt(candidateChartMeters, probeElevationMeters - gradientDeltaMeters),
            sampleSignedDistanceAt({candidateChartMeters.x, candidateChartMeters.y + gradientDeltaMeters},
                                   probeElevationMeters) -
                sampleSignedDistanceAt({candidateChartMeters.x, candidateChartMeters.y - gradientDeltaMeters},
                                       probeElevationMeters),
        };
        const double gradientLength = glm::length(gradient);
        glm::dvec3 stepDirection{0.0, 1.0, 0.0};
        if (std::isfinite(gradientLength) && gradientLength > 1.0e-6) {
            stepDirection = gradient / gradientLength;
            if (stepDirection.y < 0.0 && feetDistance <= targetClearanceMeters) {
                stepDirection.y = 0.0;
                const double horizontalLength = glm::length(stepDirection);
                stepDirection =
                    horizontalLength > 1.0e-4 ? (stepDirection / horizontalLength) : glm::dvec3{0.0, 1.0, 0.0};
            }
        }
        candidateChartMeters += glm::dvec2{stepDirection.x, stepDirection.z} * escapeStepMeters;
        candidateFeetElevationMeters += stepDirection.y * escapeStepMeters;
    }

    if (!escaped) {
        glm::dvec2 fallbackChartMeters = explorer.chartMeters;
        double fallbackFeetElevationMeters = feetElevationMetersInOut;
        for (int stepIndex = 0; stepIndex < maximumEscapeSteps; ++stepIndex) {
            fallbackFeetElevationMeters += escapeStepMeters;
            if (sampleSignedDistanceAt(fallbackChartMeters, fallbackFeetElevationMeters) > targetClearanceMeters &&
                sampleSignedDistanceAt(fallbackChartMeters, fallbackFeetElevationMeters + playerHeightMeters) >
                    targetClearanceMeters) {
                candidateChartMeters = fallbackChartMeters;
                candidateFeetElevationMeters = fallbackFeetElevationMeters;
                escaped = true;
                break;
            }
        }
    }

    if (escaped) {
        explorer.chartMeters = candidateChartMeters;
        feetElevationMetersInOut = candidateFeetElevationMeters;
    }
    return escaped;
}

} // namespace derivean::engine::surfaceExplorer::detail
