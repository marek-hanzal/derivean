#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t maximumUpwindFetchWalkSteps = 48U;

// Parallel-transports the upwind unit tangent along a great circle across open-water Voronoi cells,
// stopping cleanly at dry coastlines, consolidated pack ice (>= 85% cover), or maximumPlanetaryWaveFetchMeters.
[[nodiscard]] inline double traceUpwindOceanFetchMeters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                        std::span<const std::uint8_t> openWaterMask,
                                                        std::uint32_t startCell,
                                                        core::Vector3Double upwindDirectionUnit,
                                                        double characteristicCellSpacingMeters) noexcept {
    if (startCell >= grid.totalCellCount || openWaterMask[startCell] == 0U) {
        return 0.0;
    }
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const core::Vector3Double greatCircleNormal =
        core::normalizeVector(core::computeCrossProduct(grid.cellDirections[startCell], upwindDirectionUnit));
    const bool hasValidGreatCircle = core::computeVectorLength(greatCircleNormal) > 1.0e-9;
    std::array<std::uint32_t, maximumUpwindFetchWalkSteps> visitedCells{};
    std::size_t visitedCount = 0U;
    std::uint32_t currentCell = startCell;
    double accumulatedFetchMeters = 0.0;

    for (std::size_t stepIndex = 0U; stepIndex < maximumUpwindFetchWalkSteps; ++stepIndex) {
        visitedCells[visitedCount++] = currentCell;
        const core::Vector3Double& currentDirection = grid.cellDirections[currentCell];
        const core::Vector3Double localUpwindUnit =
            hasValidGreatCircle ? core::normalizeVector(core::computeCrossProduct(greatCircleNormal, currentDirection))
                                : upwindDirectionUnit;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
        std::uint32_t bestNeighbor = grid.totalCellCount;
        double bestAlignment = 0.25;
        double bestStepMeters = 0.0;

        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[currentCell][slot];
            if (neighborIndex >= grid.totalCellCount) {
                continue;
            }
            const core::Vector3Double chord =
                core::subtractVectors(grid.cellDirections[neighborIndex], currentDirection);
            const double chordLength = core::computeVectorLength(chord);
            if (!(chordLength > 1.0e-12)) {
                continue;
            }
            const double alignment = core::computeDotProduct(chord, localUpwindUnit) / chordLength;
            if (alignment > bestAlignment) {
                bestAlignment = alignment;
                bestNeighbor = neighborIndex;
                bestStepMeters = 2.0 * planetRadiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
            }
        }
        if (bestNeighbor >= grid.totalCellCount) {
            accumulatedFetchMeters += 0.35 * characteristicCellSpacingMeters;
            break;
        }
        if (openWaterMask[bestNeighbor] == 0U) {
            accumulatedFetchMeters += 0.35 * bestStepMeters;
            break;
        }
        bool alreadyVisited = false;
        for (std::size_t checkIndex = 0U; checkIndex < visitedCount; ++checkIndex) {
            if (visitedCells[checkIndex] == bestNeighbor) {
                alreadyVisited = true;
                break;
            }
        }
        if (alreadyVisited) {
            break;
        }
        accumulatedFetchMeters = std::min(accumulatedFetchMeters + bestStepMeters, maximumPlanetaryWaveFetchMeters);
        if (accumulatedFetchMeters >= maximumPlanetaryWaveFetchMeters) {
            break;
        }
        currentCell = bestNeighbor;
    }
    return std::clamp(accumulatedFetchMeters, 0.0, maximumPlanetaryWaveFetchMeters);
}

} // namespace derivean::simulation::columnHydrosphere::detail
