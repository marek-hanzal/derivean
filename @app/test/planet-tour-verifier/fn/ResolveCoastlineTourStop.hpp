#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-tour-verifier/fn/TourStopGeometryHelpers.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::application::planetTour::detail {

struct ResolvedCoastlineAnchor {
    glm::dvec3 landingDirectionUnit{0.0, 0.0, 1.0};
    double yawRadians = 0.45;
};

// Bisects Voronoi ocean-land boundary edges to locate a shallow sunlit coastal shelf (~22 m water depth) oriented
// obliquely toward adjacent coastal cliffs.
[[nodiscard]] inline ResolvedCoastlineAnchor resolveCoastlineTourAnchor(
    const simulation::planetColumns::PlanetColumns& columns,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const glm::dvec3& fallbackDirectionUnit) noexcept {
    ResolvedCoastlineAnchor selected{.landingDirectionUnit = fallbackDirectionUnit, .yawRadians = 0.45};
    if (!columns.grid) {
        return selected;
    }

    const auto& grid = *columns.grid;
    const auto& waterDepths = planetary.hydrosphere.cellWaterDepthMeters;
    const auto& surfaceIce = planetary.hydrosphere.cellSurfaceIceFraction;
    const auto isDryColumn = [&](std::uint32_t columnIndex) noexcept {
        return columnIndex >= waterDepths.size() || waterDepths[columnIndex] <= 0.0f;
    };

    double bestCoastScore = -std::numeric_limits<double>::infinity();
    std::uint32_t hintTriangle = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const bool firstLiquidOcean = firstIndex < waterDepths.size() && waterDepths[firstIndex] > 12.0f &&
                                      (firstIndex >= surfaceIce.size() || surfaceIce[firstIndex] < 0.02f);
        const bool secondLiquidOcean = secondIndex < waterDepths.size() && waterDepths[secondIndex] > 12.0f &&
                                       (secondIndex >= surfaceIce.size() || surfaceIce[secondIndex] < 0.02f);
        if (!((firstLiquidOcean && isDryColumn(secondIndex)) || (secondLiquidOcean && isDryColumn(firstIndex)))) {
            continue;
        }
        const std::uint32_t wetIndex = firstLiquidOcean ? firstIndex : secondIndex;
        const std::uint32_t dryIndex = firstLiquidOcean ? secondIndex : firstIndex;
        const glm::dvec3 wetUnit = toGlmDirection(grid.cellDirections[wetIndex]);
        const glm::dvec3 dryUnit = toGlmDirection(grid.cellDirections[dryIndex]);

        double lowWetFraction = 0.0;
        double highWetFraction = 1.0;
        double chosenDepthMeters = 0.0;
        glm::dvec3 chosenUnit = glm::normalize(wetUnit + dryUnit);
        for (int iteration = 0; iteration < 14; ++iteration) {
            const double midpointFraction = 0.5 * (lowWetFraction + highWetFraction);
            const glm::dvec3 probeUnit =
                glm::normalize(wetUnit * midpointFraction + dryUnit * (1.0 - midpointFraction));
            const auto sample =
                engine::surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, probeUnit, hintTriangle);
            const double depthMeters = sample.oceanSurfaceDecomposition.hasWater
                                           ? sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters
                                           : 0.0;
            if (depthMeters < 22.0) {
                lowWetFraction = midpointFraction;
            } else {
                highWetFraction = midpointFraction;
                chosenDepthMeters = depthMeters;
                chosenUnit = probeUnit;
            }
        }
        if (chosenDepthMeters < 8.0 || chosenDepthMeters > 75.0) {
            continue;
        }
        const glm::dvec3 inlandRaw = dryUnit - chosenUnit * glm::dot(dryUnit, chosenUnit);
        if (!(glm::length(inlandRaw) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 inlandUnit = glm::normalize(inlandRaw);
        const glm::dvec3 tangentUnit = glm::normalize(glm::cross(chosenUnit, inlandUnit));
        const double dryReliefBonus = std::clamp(columns.elevationMeters[dryIndex] / 500.0, 0.0, 4.0);
        const double score = dryReliefBonus - std::abs(chosenDepthMeters - 22.0) * 0.15;
        if (score > bestCoastScore) {
            bestCoastScore = score;
            selected.landingDirectionUnit = chosenUnit;
            selected.yawRadians =
                computeHorizontalYawTowardDirection(chosenUnit, inlandUnit * 0.84 + tangentUnit * 0.54);
        }
    }
    return selected;
}

} // namespace derivean::application::planetTour::detail
