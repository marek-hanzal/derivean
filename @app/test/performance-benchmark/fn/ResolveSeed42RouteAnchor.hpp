#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::application::benchmark {

// Deterministic sunlit landing anchor on Seed 42 chosen along a coastal shelf so ocean waves, cliffs, surfels,
// and inland terrain are all exercised along the fixed flight route.
struct Seed42RouteAnchor {
    core::Vector3Double landingDirectionUnit{0.0, 0.0, 1.0};
    glm::dvec3 lookDirectionUnit{1.0, 0.0, 0.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double waterDepthMeters = 0.0;
    bool valid = false;
};

[[nodiscard]] inline Seed42RouteAnchor resolveSeed42RouteAnchor(const engine::planetRun::Snapshot& snapshot,
                                                                const glm::dvec3& sunDirectionUnit) {
    Seed42RouteAnchor selected{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return selected;
    }

    const auto& planetary = *relief->planetaryCells;
    const auto& grid = *planetary.grid;
    const auto& waterDepths = planetary.hydrosphere.cellWaterDepthMeters;
    const auto& surfaceIce = planetary.hydrosphere.cellSurfaceIceFraction;

    double bestScore = -1.0e9;
    std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    if (planetary.hasAuthoritativeSurfaceWater) {
        for (const auto& edge : grid.edges) {
            const std::uint32_t firstIndex = edge.firstCellIndex;
            const std::uint32_t secondIndex = edge.secondCellIndex;
            const bool firstLiquidOcean = firstIndex < waterDepths.size() && waterDepths[firstIndex] > 12.0f &&
                                          (firstIndex >= surfaceIce.size() || surfaceIce[firstIndex] < 0.02f);
            const bool secondLiquidOcean = secondIndex < waterDepths.size() && waterDepths[secondIndex] > 12.0f &&
                                           (secondIndex >= surfaceIce.size() || surfaceIce[secondIndex] < 0.02f);
            const bool firstDryLand = firstIndex >= waterDepths.size() || waterDepths[firstIndex] <= 0.0f;
            const bool secondDryLand = secondIndex >= waterDepths.size() || waterDepths[secondIndex] <= 0.0f;
            if (!((firstLiquidOcean && secondDryLand) || (secondLiquidOcean && firstDryLand))) {
                continue;
            }

            const std::uint32_t wetCellIndex = firstLiquidOcean ? firstIndex : secondIndex;
            const std::uint32_t dryCellIndex = firstLiquidOcean ? secondIndex : firstIndex;
            const auto& wetCore = grid.cellDirections[wetCellIndex];
            const auto& dryCore = grid.cellDirections[dryCellIndex];
            const glm::dvec3 wetUnit{wetCore.coordinateX, wetCore.coordinateY, wetCore.coordinateZ};
            const glm::dvec3 dryUnit{dryCore.coordinateX, dryCore.coordinateY, dryCore.coordinateZ};
            const glm::dvec3 midpointUnit = glm::normalize(wetUnit + dryUnit);
            const double sunAlignment = glm::dot(midpointUnit, sunDirectionUnit);
            if (sunAlignment < 0.30) {
                continue;
            }

            // Bisect along the coast-crossing Voronoi edge to land directly over shallow shelf water (~24 m)
            // facing obliquely inland along the shoreline.
            double lowWetFraction = 0.0;
            double highWetFraction = 1.0;
            double sampledDepthMeters = 0.0;
            glm::dvec3 chosenUnit = midpointUnit;
            for (int iteration = 0; iteration < 16; ++iteration) {
                const double probeFraction = 0.5 * (lowWetFraction + highWetFraction);
                const glm::dvec3 probeUnit = glm::normalize(wetUnit * probeFraction + dryUnit * (1.0 - probeFraction));
                const auto sample =
                    engine::surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, probeUnit, hintTriangleIndex);
                const double depthMeters = sample.oceanSurfaceDecomposition.hasWater
                                               ? sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters
                                               : 0.0;
                if (depthMeters < 24.0) {
                    lowWetFraction = probeFraction;
                } else {
                    highWetFraction = probeFraction;
                    sampledDepthMeters = depthMeters;
                    chosenUnit = probeUnit;
                }
            }
            if (sampledDepthMeters < 8.0 || sampledDepthMeters > 80.0) {
                continue;
            }

            const glm::dvec3 inlandRaw = dryUnit - chosenUnit * glm::dot(dryUnit, chosenUnit);
            if (!(glm::length(inlandRaw) > 1.0e-12)) {
                continue;
            }
            const glm::dvec3 inlandUnit = glm::normalize(inlandRaw);
            const glm::dvec3 coastTangentUnit = glm::normalize(glm::cross(chosenUnit, inlandUnit));
            const double dryElevationMeters = dryCellIndex < planetary.cellElevationsMeters.size()
                                                  ? planetary.cellElevationsMeters[dryCellIndex]
                                                  : 0.0;
            const double reliefBonus = std::clamp(dryElevationMeters / 600.0, 0.0, 3.0);
            const double score = sunAlignment * 10.0 + reliefBonus - std::abs(sampledDepthMeters - 24.0) * 0.2;
            if (score > bestScore) {
                bestScore = score;
                const auto geographic =
                    simulation::sphere::computeGeographicCoordinatesDegrees({chosenUnit.x, chosenUnit.y, chosenUnit.z});
                selected = Seed42RouteAnchor{
                    .landingDirectionUnit = {chosenUnit.x, chosenUnit.y, chosenUnit.z},
                    .lookDirectionUnit = glm::normalize(coastTangentUnit * 0.55 + inlandUnit * 0.835),
                    .latitudeDegrees = geographic.latitudeDegrees,
                    .longitudeDegrees = geographic.longitudeDegrees,
                    .waterDepthMeters = sampledDepthMeters,
                    .valid = true,
                };
            }
        }
    }

    if (selected.valid) {
        return selected;
    }

    // Fallback for airless/dry archives without liquid ocean: pick the highest-sunlight steep topographic cell.
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& cellCore = grid.cellDirections[cellIndex];
        const glm::dvec3 cellUnit{cellCore.coordinateX, cellCore.coordinateY, cellCore.coordinateZ};
        const double sunAlignment = glm::dot(cellUnit, sunDirectionUnit);
        const double elevationMeters =
            cellIndex < planetary.cellElevationsMeters.size() ? planetary.cellElevationsMeters[cellIndex] : 0.0;
        const double score = sunAlignment * 10.0 + elevationMeters * 0.001;
        if (score > bestScore) {
            bestScore = score;
            const glm::dvec3 referenceAxis =
                std::abs(cellUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
            const glm::dvec3 eastUnit = glm::normalize(glm::cross(referenceAxis, cellUnit));
            const auto geographic =
                simulation::sphere::computeGeographicCoordinatesDegrees({cellUnit.x, cellUnit.y, cellUnit.z});
            selected = Seed42RouteAnchor{
                .landingDirectionUnit = {cellUnit.x, cellUnit.y, cellUnit.z},
                .lookDirectionUnit = eastUnit,
                .latitudeDegrees = geographic.latitudeDegrees,
                .longitudeDegrees = geographic.longitudeDegrees,
                .waterDepthMeters = 0.0,
                .valid = true,
            };
        }
    }
    return selected;
}

} // namespace derivean::application::benchmark
