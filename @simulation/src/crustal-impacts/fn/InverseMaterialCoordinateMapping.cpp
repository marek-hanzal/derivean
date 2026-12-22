#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMappingInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Single-owner inverse Lagrangian seed cell selector shared by mapMaterialDirectionToWorldDirection and
// prepareRegionalImpactCraterSet so hoisted gathers preserve exact direct-sampler seed semantics.
std::uint32_t resolveMaterialInverseSeedCell(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                             const ImpactCraterCatalog& catalog,
                                             std::uint32_t targetGenerationIdentifier,
                                             std::uint32_t worldHintCellIndex) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U) {
        return 0U;
    }
    std::uint32_t currentCell = worldHintCellIndex < cellCount ? worldHintCellIndex : 0U;
    if (readCellSurfaceGenerationId(catalog, currentCell) != targetGenerationIdentifier) {
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor < cellCount && readCellSurfaceGenerationId(catalog, neighbor) == targetGenerationIdentifier) {
                currentCell = neighbor;
                break;
            }
        }
    }
    return currentCell;
}

// Tile-independent exact inverse Lagrangian map: maps a candidate crater's material-space center back to its exact
// current world-space direction via steepest-ascent in material space + incident Delaunay barycentric inversion.
core::Vector3Double mapMaterialDirectionToWorldDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& materialUnitDirection, std::uint32_t targetGenerationIdentifier,
    std::uint32_t worldHintCellIndex, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || cellCount == 0U || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return materialUnitDirection;
    }

    const auto readOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
        if (preNormalizedOrigins != nullptr && cellIndex < preNormalizedOrigins->size()) {
            return (*preNormalizedOrigins)[cellIndex];
        }
        return readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
    };

    // Seed greedy walk on a cell matching targetGenerationIdentifier in the 1-ring around worldHintCellIndex.
    std::uint32_t currentCell =
        resolveMaterialInverseSeedCell(surfaceGrid, catalog, targetGenerationIdentifier, worldHintCellIndex);

    double bestDot = core::computeDotProduct(readOrigin(currentCell), materialUnitDirection);
    for (std::uint32_t walkStep = 0U; walkStep < 12U; ++walkStep) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount || readCellSurfaceGenerationId(catalog, neighbor) != targetGenerationIdentifier) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(readOrigin(neighbor), materialUnitDirection);
            if (neighborDot > bestDot) {
                bestDot = neighborDot;
                improvedCell = neighbor;
            }
        }
        if (improvedCell == currentCell) {
            break;
        }
        currentCell = improvedCell;
    }

    // Invert the actual enclosing material-space Delaunay triangle incident to currentCell (verifying adjacency
    // because cellNeighborIndices is stored in edge-discovery order rather than cyclic CCW order).
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
    const core::Vector3Double originCenter = readOrigin(currentCell);
    for (std::uint8_t firstSlot = 0U; firstSlot < degree; ++firstSlot) {
        const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[currentCell][firstSlot];
        if (firstNeighbor >= cellCount ||
            readCellSurfaceGenerationId(catalog, firstNeighbor) != targetGenerationIdentifier) {
            continue;
        }
        for (std::uint8_t secondSlot = static_cast<std::uint8_t>(firstSlot + 1U); secondSlot < degree; ++secondSlot) {
            const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[currentCell][secondSlot];
            if (secondNeighbor >= cellCount ||
                readCellSurfaceGenerationId(catalog, secondNeighbor) != targetGenerationIdentifier ||
                !areVoronoiCellsAdjacent(surfaceGrid, firstNeighbor, secondNeighbor)) {
                continue;
            }
            const core::Vector3Double originFirst = readOrigin(firstNeighbor);
            const core::Vector3Double originSecond = readOrigin(secondNeighbor);
            std::array<double, 3U> barycentricWeights{};
            if (detail::tryComputeSphericalTriangleBarycentricWeights(materialUnitDirection, originCenter, originFirst,
                                                                      originSecond, barycentricWeights)) {
                const auto& worldCenter = surfaceGrid.cellDirections[currentCell];
                const auto& worldFirst = surfaceGrid.cellDirections[firstNeighbor];
                const auto& worldSecond = surfaceGrid.cellDirections[secondNeighbor];
                const core::Vector3Double worldBlended{
                    barycentricWeights[0U] * worldCenter.coordinateX + barycentricWeights[1U] * worldFirst.coordinateX +
                        barycentricWeights[2U] * worldSecond.coordinateX,
                    barycentricWeights[0U] * worldCenter.coordinateY + barycentricWeights[1U] * worldFirst.coordinateY +
                        barycentricWeights[2U] * worldSecond.coordinateY,
                    barycentricWeights[0U] * worldCenter.coordinateZ + barycentricWeights[1U] * worldFirst.coordinateZ +
                        barycentricWeights[2U] * worldSecond.coordinateZ,
                };
                if (core::computeDotProduct(worldBlended, worldBlended) > 1.0e-12) {
                    return core::normalizeVector(worldBlended);
                }
            }
        }
    }

    return rotateDirectionMinimal(originCenter, surfaceGrid.cellDirections[currentCell], materialUnitDirection);
}

} // namespace derivean::simulation::crustalImpacts
