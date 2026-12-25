#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::engine::surfaceExplorer::detail {

[[nodiscard]] inline float computeCellTopographicReliefSlope(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                             std::span<const double> cellElevationsMeters,
                                                             double planetRadiusMeters, std::uint32_t cellCount,
                                                             std::uint32_t columnIndex, float gradientEast,
                                                             float gradientNorth) noexcept {
    double reliefSlope = std::hypot(static_cast<double>(gradientEast), static_cast<double>(gradientNorth));
    if (grid.cellNeighborIndices.size() != cellCount || grid.cellPolygonVertexCounts.size() != cellCount ||
        grid.cellDirections.size() != cellCount || cellElevationsMeters.size() != cellCount ||
        !(planetRadiusMeters > 0.0)) {
        return std::isfinite(reliefSlope) ? static_cast<float>(reliefSlope) : 0.0f;
    }
    const double selfElevationMeters = cellElevationsMeters[columnIndex];
    if (!std::isfinite(selfElevationMeters)) {
        return std::isfinite(reliefSlope) ? static_cast<float>(reliefSlope) : 0.0f;
    }
    const auto& selfDirection = grid.cellDirections[columnIndex];
    const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[columnIndex], 6U);
    double squaredChordSlopeSum = 0.0;
    std::uint32_t validNeighborCount = 0U;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= cellCount) {
            continue;
        }
        const double neighborElevationMeters = cellElevationsMeters[neighborIndex];
        if (!std::isfinite(neighborElevationMeters)) {
            continue;
        }
        const auto& neighborDirection = grid.cellDirections[neighborIndex];
        const double differenceX = neighborDirection.coordinateX - selfDirection.coordinateX;
        const double differenceY = neighborDirection.coordinateY - selfDirection.coordinateY;
        const double differenceZ = neighborDirection.coordinateZ - selfDirection.coordinateZ;
        const double halfChordLength =
            0.5 * std::sqrt(differenceX * differenceX + differenceY * differenceY + differenceZ * differenceZ);
        const double arcDistanceMeters = 2.0 * planetRadiusMeters * std::asin(std::clamp(halfChordLength, 0.0, 1.0));
        if (arcDistanceMeters > 1.0) {
            const double chordSlope = (neighborElevationMeters - selfElevationMeters) / arcDistanceMeters;
            squaredChordSlopeSum += chordSlope * chordSlope;
            ++validNeighborCount;
        }
    }
    if (validNeighborCount > 0U) {
        const double rootMeanSquareChordSlope =
            std::sqrt(squaredChordSlopeSum / static_cast<double>(validNeighborCount));
        reliefSlope = std::max(reliefSlope, rootMeanSquareChordSlope);
    }
    return std::isfinite(reliefSlope) ? static_cast<float>(reliefSlope) : 0.0f;
}

// Exact Voronoi finite-volume surface Laplacian (1 / A_i) * sum_j (L_ij / d_ij) * (z_j - z_i) [1/m]: negative on
// convex mountain massifs and summits, near zero on planar ramps and plateaus, positive in concave valleys and basins.
[[nodiscard]] inline float computeCellTopographicLaplacianPerMeter(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                   std::span<const double> cellElevationsMeters,
                                                                   std::uint32_t cellCount,
                                                                   std::uint32_t columnIndex) noexcept {
    if (grid.cellAreasSquareMeters.size() != cellCount || grid.cellPolygonVertexCounts.size() != cellCount ||
        grid.cellIncidentEdgeIndices.size() != cellCount || cellElevationsMeters.size() != cellCount) {
        return 0.0f;
    }
    const double cellAreaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double selfElevationMeters = cellElevationsMeters[columnIndex];
    if (!std::isfinite(cellAreaSquareMeters) || !(cellAreaSquareMeters > 0.0) || !std::isfinite(selfElevationMeters)) {
        return 0.0f;
    }
    const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[columnIndex], 6U);
    double fluxSumMeters = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
        if (edgeIndex >= grid.edges.size()) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            (edge.firstCellIndex == columnIndex) ? edge.secondCellIndex : edge.firstCellIndex;
        if (neighborIndex >= cellCount) {
            continue;
        }
        const double neighborElevationMeters = cellElevationsMeters[neighborIndex];
        if (!std::isfinite(neighborElevationMeters) || !std::isfinite(edge.edgeLengthMeters) ||
            !(edge.edgeLengthMeters > 0.0) || !std::isfinite(edge.centerDistanceMeters) ||
            !(edge.centerDistanceMeters > 1.0)) {
            continue;
        }
        fluxSumMeters +=
            (edge.edgeLengthMeters / edge.centerDistanceMeters) * (neighborElevationMeters - selfElevationMeters);
    }
    const double laplacianPerMeter = fluxSumMeters / cellAreaSquareMeters;
    return std::isfinite(laplacianPerMeter) ? static_cast<float>(laplacianPerMeter) : 0.0f;
}

[[nodiscard]] inline float computeCellDrainageAreaRatio(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                        std::span<const float> catchmentAreaSquareMeters,
                                                        std::uint32_t columnIndex) noexcept {
    if (columnIndex >= catchmentAreaSquareMeters.size() || columnIndex >= grid.cellAreasSquareMeters.size()) {
        return 1.0f;
    }
    const double cellAreaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double catchmentArea = static_cast<double>(catchmentAreaSquareMeters[columnIndex]);
    if (!std::isfinite(cellAreaSquareMeters) || !(cellAreaSquareMeters > 0.0) || !std::isfinite(catchmentArea) ||
        !(catchmentArea > 0.0)) {
        return 1.0f;
    }
    return static_cast<float>(std::max(1.0, catchmentArea / cellAreaSquareMeters));
}

[[nodiscard]] inline bool detectAdjacentWetBasinElevation(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const float> cellWaterDepthMeters,
                                                          std::span<const double> cellWaterSurfaceElevationMeters,
                                                          std::uint32_t cellCount, std::uint32_t columnIndex,
                                                          double& highestWaterElevationMetersOut) noexcept {
    if (columnIndex >= cellCount || grid.cellPolygonVertexCounts.size() != cellCount ||
        grid.cellNeighborIndices.size() != cellCount || cellWaterDepthMeters.size() != cellCount ||
        cellWaterSurfaceElevationMeters.size() != cellCount) {
        return false;
    }
    bool foundWetNeighbor = false;
    double highestWaterElevation = -std::numeric_limits<double>::infinity();
    const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[columnIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex < cellCount && neighborIndex < cellWaterDepthMeters.size() &&
            neighborIndex < cellWaterSurfaceElevationMeters.size() && cellWaterDepthMeters[neighborIndex] > 0.0f) {
            const double neighborWaterElevation = cellWaterSurfaceElevationMeters[neighborIndex];
            if (std::isfinite(neighborWaterElevation)) {
                foundWetNeighbor = true;
                highestWaterElevation = std::max(highestWaterElevation, neighborWaterElevation);
            }
        }
    }
    if (foundWetNeighbor) {
        highestWaterElevationMetersOut = highestWaterElevation;
    }
    return foundWetNeighbor;
}

} // namespace derivean::engine::surfaceExplorer::detail
