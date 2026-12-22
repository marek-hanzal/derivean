#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Forward Lagrangian map on an already-located and canonicalized enclosing Delaunay triangle: preserves exact bitwise
// identity on stationary local plates even when distant plates drift, interpolates barycentrically inside homogeneous
// plates, and applies C^0-continuous minimal SO(3) centroid rotation across mixed-generation remelt seams.
core::Vector3Double evaluateWorldToMaterialDirectionForCanonicalTriangle(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex,
    std::uint32_t targetGenerationIdentifier, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins, const std::array<std::uint32_t, 3U>& vertexCells,
    const std::array<double, 3U>& canonicalWeights) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    const auto readOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
        if (preNormalizedOrigins != nullptr && cellIndex < preNormalizedOrigins->size()) {
            return (*preNormalizedOrigins)[cellIndex];
        }
        return readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
    };

    bool hasActiveCorner = false;
    bool allActiveCornersMatchGeneration = true;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (!(canonicalWeights[corner] > 0.0)) {
            continue;
        }
        hasActiveCorner = true;
        if (readCellSurfaceGenerationId(catalog, vertexCells[corner]) != targetGenerationIdentifier) {
            allActiveCornersMatchGeneration = false;
        }
    }
    if (hasActiveCorner && allActiveCornersMatchGeneration) {
        bool anyActiveCornerDrifted = false;
        core::Vector3Double blended{};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = canonicalWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t cellIndex = vertexCells[corner];
            const core::Vector3Double& cornerWorld = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double cornerOrigin = readOrigin(cellIndex);
            if (cornerOrigin.coordinateX != cornerWorld.coordinateX ||
                cornerOrigin.coordinateY != cornerWorld.coordinateY ||
                cornerOrigin.coordinateZ != cornerWorld.coordinateZ) {
                anyActiveCornerDrifted = true;
            }
            blended.coordinateX += weight * cornerOrigin.coordinateX;
            blended.coordinateY += weight * cornerOrigin.coordinateY;
            blended.coordinateZ += weight * cornerOrigin.coordinateZ;
        }
        if (!anyActiveCornerDrifted) {
            return worldUnitDirection;
        }
        if (core::computeDotProduct(blended, blended) > 1.0e-12) {
            return core::normalizeVector(blended);
        }
    }

    // Mixed-generation boundary triangle with >= 1 active corner in targetGenerationIdentifier: C^0-continuous centroid
    // rotation that converges smoothly to exact edge barycentric interpolation as the mismatched corner's weight -> 0.
    core::Vector3Double weightedWorld{};
    core::Vector3Double weightedOrigin{};
    bool hasMatchingActiveCorner = false;
    bool anyMatchingCornerDrifted = false;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = canonicalWeights[corner];
        if (!(weight > 0.0) ||
            readCellSurfaceGenerationId(catalog, vertexCells[corner]) != targetGenerationIdentifier) {
            continue;
        }
        const core::Vector3Double& cornerWorld = surfaceGrid.cellDirections[vertexCells[corner]];
        const core::Vector3Double cornerOrigin = readOrigin(vertexCells[corner]);
        if (cornerOrigin.coordinateX != cornerWorld.coordinateX ||
            cornerOrigin.coordinateY != cornerWorld.coordinateY ||
            cornerOrigin.coordinateZ != cornerWorld.coordinateZ) {
            anyMatchingCornerDrifted = true;
        }
        weightedWorld.coordinateX += weight * cornerWorld.coordinateX;
        weightedWorld.coordinateY += weight * cornerWorld.coordinateY;
        weightedWorld.coordinateZ += weight * cornerWorld.coordinateZ;
        weightedOrigin.coordinateX += weight * cornerOrigin.coordinateX;
        weightedOrigin.coordinateY += weight * cornerOrigin.coordinateY;
        weightedOrigin.coordinateZ += weight * cornerOrigin.coordinateZ;
        hasMatchingActiveCorner = true;
    }
    if (hasMatchingActiveCorner) {
        if (!anyMatchingCornerDrifted) {
            return worldUnitDirection;
        }
        const double worldLengthSquared = core::computeDotProduct(weightedWorld, weightedWorld);
        const double originLengthSquared = core::computeDotProduct(weightedOrigin, weightedOrigin);
        if (worldLengthSquared > 1.0e-12 && originLengthSquared > 1.0e-12) {
            const core::Vector3Double worldCentroid =
                core::scaleVector(weightedWorld, 1.0 / std::sqrt(worldLengthSquared));
            const core::Vector3Double originCentroid =
                core::scaleVector(weightedOrigin, 1.0 / std::sqrt(originLengthSquared));
            return rotateDirectionMinimal(worldCentroid, originCentroid, worldUnitDirection);
        }
    }

    // Fallback when targetGenerationIdentifier only appears in nearestCellIndex's 1-ring (not on active triangle
    // corners): anchor deterministically on nearestCellIndex's 1-ring, strictly independent of inactive vertices.
    std::uint32_t anchorCell = cellCount;
    double bestDot = -2.0;
    const auto considerAnchor = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= cellCount ||
            readCellSurfaceGenerationId(catalog, candidateCell) != targetGenerationIdentifier) {
            return;
        }
        const double candidateDot =
            core::computeDotProduct(surfaceGrid.cellDirections[candidateCell], worldUnitDirection);
        if (candidateDot > bestDot || (candidateDot == bestDot && candidateCell < anchorCell)) {
            bestDot = candidateDot;
            anchorCell = candidateCell;
        }
    };
    considerAnchor(nearestCellIndex);
    if (nearestCellIndex < cellCount) {
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            considerAnchor(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
        }
    }
    if (anchorCell < cellCount) {
        return rotateDirectionMinimal(surfaceGrid.cellDirections[anchorCell], readOrigin(anchorCell),
                                      worldUnitDirection);
    }
    return worldUnitDirection;
}

// Forward Lagrangian map: maps current world-space unitDirection to its advected material-origin direction for
// targetGenerationIdentifier (exact C^0 barycentric interpolation inside homogeneous plates; minimal rotation across
// remelt seams).
core::Vector3Double evaluateWorldToMaterialDirectionForGeneration(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex,
    std::uint32_t targetGenerationIdentifier, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins,
    const std::array<std::uint32_t, 3U>* preLocatedVertices, const std::array<double, 3U>* preLocatedWeights) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    std::array<std::uint32_t, 3U> vertexCells{};
    std::array<double, 3U> barycentricWeights{};
    if (preLocatedVertices != nullptr && preLocatedWeights != nullptr) {
        vertexCells = *preLocatedVertices;
        barycentricWeights = *preLocatedWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, worldUnitDirection, nearestCellIndex, vertexCells,
                                            barycentricWeights);
    }

    const std::array<double, 3U> canonicalWeights = canonicalizeDelaunayBarycentricWeights(barycentricWeights);
    return evaluateWorldToMaterialDirectionForCanonicalTriangle(
        surfaceGrid, catalog, worldUnitDirection, nearestCellIndex, targetGenerationIdentifier, hasMaterialOriginDrift,
        preNormalizedOrigins, vertexCells, canonicalWeights);
}

} // namespace derivean::simulation::crustalImpacts
