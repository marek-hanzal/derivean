// Cohesive material-bound impact coordinate mapping & continuous burial header (~330 lines): owns minimal SO(3)
// rotations, 1-ring surface generation enumeration, forward/inverse Lagrangian maps, and baked relief sampling.
#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

[[nodiscard]] inline core::Vector3Double readCellMaterialOriginDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t cellIndex) noexcept {
    if (cellIndex < catalog.cellMaterialOriginX.size() && cellIndex < catalog.cellMaterialOriginY.size() &&
        cellIndex < catalog.cellMaterialOriginZ.size()) {
        const core::Vector3Double origin{
            static_cast<double>(catalog.cellMaterialOriginX[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginY[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginZ[cellIndex]),
        };
        const double lengthSquared = core::computeDotProduct(origin, origin);
        if (lengthSquared > 1.0e-12) {
            return core::scaleVector(origin, 1.0 / std::sqrt(lengthSquared));
        }
    }
    return surfaceGrid.cellDirections[cellIndex];
}

[[nodiscard]] inline std::uint32_t readCellSurfaceGenerationId(const ImpactCraterCatalog& catalog,
                                                               std::uint32_t cellIndex) noexcept {
    return cellIndex < catalog.cellSurfaceGenerationId.size() ? catalog.cellSurfaceGenerationId[cellIndex] : 0U;
}

// Continuous monotonic burial ramp B_now - B(F_arrival) with zero discontinuous 150 m reset cliff.
[[nodiscard]] inline double evaluateBurialFillForArrivalFluence(const ImpactCraterCatalog& catalog,
                                                                std::uint32_t cellIndex,
                                                                double arrivalFluence) noexcept {
    if (cellIndex >= catalog.cellImpactBurialDepthMeters.size()) {
        return 0.0;
    }
    const double burialDepthMeters = static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]);
    if (!(burialDepthMeters > 0.0)) {
        return 0.0;
    }
    const double ceilingFluence = cellIndex < catalog.cellImpactBurialFluenceCeiling.size()
                                      ? static_cast<double>(catalog.cellImpactBurialFluenceCeiling[cellIndex])
                                      : 0.0;
    const double floorFluence = cellIndex < catalog.cellImpactBurialFluenceFloor.size()
                                    ? static_cast<double>(catalog.cellImpactBurialFluenceFloor[cellIndex])
                                    : 0.0;
    if (arrivalFluence <= floorFluence) {
        return burialDepthMeters;
    }
    if (arrivalFluence >= ceilingFluence || !(ceilingFluence > floorFluence)) {
        return 0.0;
    }
    const double fraction = (ceilingFluence - arrivalFluence) / (ceilingFluence - floorFluence);
    return burialDepthMeters * std::clamp(fraction, 0.0, 1.0);
}

// Minimal SO(3) rotation mapping fromUnit -> toUnit applied to vectorToRotate (zero trig, zero sqrt).
[[nodiscard]] inline core::Vector3Double rotateDirectionMinimal(const core::Vector3Double& fromUnit,
                                                                const core::Vector3Double& toUnit,
                                                                const core::Vector3Double& vectorToRotate) noexcept {
    const double cosineAngle = std::clamp(core::computeDotProduct(fromUnit, toUnit), -1.0, 1.0);
    if (cosineAngle > 1.0 - 1.0e-14) {
        return vectorToRotate;
    }
    if (cosineAngle < -1.0 + 1.0e-10) {
        // Near-antipodal fallback: 180-degree rotation around an axis orthogonal to fromUnit.
        const core::Vector3Double referenceAxis = std::abs(fromUnit.coordinateX) < 0.9
                                                      ? core::Vector3Double{1.0, 0.0, 0.0}
                                                      : core::Vector3Double{0.0, 1.0, 0.0};
        const core::Vector3Double axis = core::normalizeVector(core::computeCrossProduct(fromUnit, referenceAxis));
        const double axisDot = core::computeDotProduct(axis, vectorToRotate);
        return core::normalizeVector(core::subtractVectors(core::scaleVector(axis, 2.0 * axisDot), vectorToRotate));
    }
    const core::Vector3Double crossAxis = core::computeCrossProduct(fromUnit, toUnit);
    const core::Vector3Double crossProduct = core::computeCrossProduct(crossAxis, vectorToRotate);
    const double axisProjection = core::computeDotProduct(crossAxis, vectorToRotate) / (1.0 + cosineAngle);
    const core::Vector3Double rotated{
        cosineAngle * vectorToRotate.coordinateX + crossProduct.coordinateX + axisProjection * crossAxis.coordinateX,
        cosineAngle * vectorToRotate.coordinateY + crossProduct.coordinateY + axisProjection * crossAxis.coordinateY,
        cosineAngle * vectorToRotate.coordinateZ + crossProduct.coordinateZ + axisProjection * crossAxis.coordinateZ,
    };
    return core::normalizeVector(rotated);
}

// Collects sorted unique solid-crust surface generation identifiers across centerCellIndex and its 1-ring neighbors.
[[nodiscard]] inline std::uint32_t collectOneRingActiveSurfaceGenerations(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t centerCellIndex, std::array<std::uint32_t, 8U>& generationsOut) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (centerCellIndex >= cellCount) {
        return 0U;
    }
    if (catalog.cellSurfaceGenerationId.size() != cellCount) {
        generationsOut[0U] = 0U;
        return 1U;
    }

    std::uint32_t uniqueCount = 0U;
    const auto tryInsertCellGeneration = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= cellCount || cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() ||
            !(catalog.cellImpactFluencePerSquareKilometer[cellIndex] > 0.0F)) {
            return;
        }
        const std::uint32_t generation = catalog.cellSurfaceGenerationId[cellIndex];
        for (std::uint32_t existing = 0U; existing < uniqueCount; ++existing) {
            if (generationsOut[existing] == generation) {
                return;
            }
        }
        if (uniqueCount < generationsOut.size()) {
            generationsOut[uniqueCount++] = generation;
        }
    };

    tryInsertCellGeneration(centerCellIndex);
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[centerCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        tryInsertCellGeneration(surfaceGrid.cellNeighborIndices[centerCellIndex][slot]);
    }
    std::sort(generationsOut.begin(), generationsOut.begin() + uniqueCount);
    return uniqueCount;
}

// Forward Lagrangian map: maps current world-space unitDirection to its advected material-origin direction for
// targetGenerationId (exact C^0 barycentric interpolation inside homogeneous plates; minimal rotation across remelt
// seams).
[[nodiscard]] inline core::Vector3Double evaluateWorldToMaterialDirectionForGeneration(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex, std::uint32_t targetGenerationId,
    bool hasMaterialOriginDrift) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, worldUnitDirection);
    const bool allVerticesMatchGeneration =
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[0U]) == targetGenerationId &&
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[1U]) == targetGenerationId &&
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[2U]) == targetGenerationId;
    if (allVerticesMatchGeneration) {
        const core::Vector3Double origin0 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[0U]);
        const core::Vector3Double origin1 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[1U]);
        const core::Vector3Double origin2 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[2U]);
        const core::Vector3Double blended{
            location.barycentricWeights[0U] * origin0.coordinateX +
                location.barycentricWeights[1U] * origin1.coordinateX +
                location.barycentricWeights[2U] * origin2.coordinateX,
            location.barycentricWeights[0U] * origin0.coordinateY +
                location.barycentricWeights[1U] * origin1.coordinateY +
                location.barycentricWeights[2U] * origin2.coordinateY,
            location.barycentricWeights[0U] * origin0.coordinateZ +
                location.barycentricWeights[1U] * origin1.coordinateZ +
                location.barycentricWeights[2U] * origin2.coordinateZ,
        };
        if (core::computeDotProduct(blended, blended) > 1.0e-12) {
            return core::normalizeVector(blended);
        }
    }

    // Remelt boundary triangle: anchor on the nearest cell in the 1-ring matching targetGenerationId.
    std::uint32_t anchorCell = cellCount;
    double bestDot = -2.0;
    const auto considerAnchor = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= cellCount || readCellSurfaceGenerationId(catalog, candidateCell) != targetGenerationId) {
            return;
        }
        const double candidateDot =
            core::computeDotProduct(surfaceGrid.cellDirections[candidateCell], worldUnitDirection);
        if (candidateDot > bestDot) {
            bestDot = candidateDot;
            anchorCell = candidateCell;
        }
    };
    considerAnchor(nearestCellIndex);
    for (std::uint32_t vertexCell : location.vertexCellIndices) {
        considerAnchor(vertexCell);
    }
    if (nearestCellIndex < cellCount) {
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            considerAnchor(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
        }
    }
    if (anchorCell < cellCount) {
        return rotateDirectionMinimal(surfaceGrid.cellDirections[anchorCell],
                                      readCellMaterialOriginDirection(surfaceGrid, catalog, anchorCell),
                                      worldUnitDirection);
    }
    return worldUnitDirection;
}

// Tile-independent exact inverse Lagrangian map: maps a candidate crater's material-space center back to its exact
// current world-space direction via steepest-ascent in material space + incident Delaunay barycentric inversion.
[[nodiscard]] inline core::Vector3Double mapMaterialDirectionToWorldDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& materialUnitDirection, std::uint32_t targetGenerationId,
    std::uint32_t worldHintCellIndex, bool hasMaterialOriginDrift) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || cellCount == 0U || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return materialUnitDirection;
    }

    // Seed greedy walk on a cell matching targetGenerationId in the 1-ring around worldHintCellIndex.
    std::uint32_t currentCell = worldHintCellIndex < cellCount ? worldHintCellIndex : 0U;
    if (readCellSurfaceGenerationId(catalog, currentCell) != targetGenerationId) {
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor < cellCount && readCellSurfaceGenerationId(catalog, neighbor) == targetGenerationId) {
                currentCell = neighbor;
                break;
            }
        }
    }

    double bestDot = core::computeDotProduct(readCellMaterialOriginDirection(surfaceGrid, catalog, currentCell),
                                             materialUnitDirection);
    for (std::uint32_t walkStep = 0U; walkStep < 12U; ++walkStep) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount || readCellSurfaceGenerationId(catalog, neighbor) != targetGenerationId) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(
                readCellMaterialOriginDirection(surfaceGrid, catalog, neighbor), materialUnitDirection);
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

    // Invert the enclosing material-space Delaunay triangle incident to currentCell.
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
    const core::Vector3Double originCenter = readCellMaterialOriginDirection(surfaceGrid, catalog, currentCell);
    for (std::uint8_t slot = 0U; slot < degree; ++slot) {
        const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
        const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[currentCell][(slot + 1U) % degree];
        if (firstNeighbor >= cellCount || secondNeighbor >= cellCount ||
            readCellSurfaceGenerationId(catalog, firstNeighbor) != targetGenerationId ||
            readCellSurfaceGenerationId(catalog, secondNeighbor) != targetGenerationId) {
            continue;
        }
        const core::Vector3Double originFirst = readCellMaterialOriginDirection(surfaceGrid, catalog, firstNeighbor);
        const core::Vector3Double originSecond = readCellMaterialOriginDirection(surfaceGrid, catalog, secondNeighbor);
        const double determinant =
            core::computeDotProduct(originCenter, core::computeCrossProduct(originFirst, originSecond));
        if (!(std::abs(determinant) > 1.0e-14)) {
            continue;
        }
        const double orientationSign = determinant >= 0.0 ? 1.0 : -1.0;
        const double volumeCenter =
            orientationSign *
            core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originFirst, originSecond));
        const double volumeFirst =
            orientationSign *
            core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originSecond, originCenter));
        const double volumeSecond =
            orientationSign *
            core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originCenter, originFirst));
        const double tolerance = -1.0e-11 * std::abs(determinant);
        if (volumeCenter >= tolerance && volumeFirst >= tolerance && volumeSecond >= tolerance) {
            const double weightCenter = std::max(0.0, volumeCenter);
            const double weightFirst = std::max(0.0, volumeFirst);
            const double weightSecond = std::max(0.0, volumeSecond);
            const double weightSum = weightCenter + weightFirst + weightSecond;
            if (weightSum > 1.0e-18) {
                const auto& worldCenter = surfaceGrid.cellDirections[currentCell];
                const auto& worldFirst = surfaceGrid.cellDirections[firstNeighbor];
                const auto& worldSecond = surfaceGrid.cellDirections[secondNeighbor];
                const core::Vector3Double worldBlended{
                    weightCenter * worldCenter.coordinateX + weightFirst * worldFirst.coordinateX +
                        weightSecond * worldSecond.coordinateX,
                    weightCenter * worldCenter.coordinateY + weightFirst * worldFirst.coordinateY +
                        weightSecond * worldSecond.coordinateY,
                    weightCenter * worldCenter.coordinateZ + weightFirst * worldFirst.coordinateZ +
                        weightSecond * worldSecond.coordinateZ,
                };
                if (core::computeDotProduct(worldBlended, worldBlended) > 1.0e-12) {
                    return core::normalizeVector(worldBlended);
                }
            }
        }
    }

    return rotateDirectionMinimal(originCenter, surfaceGrid.cellDirections[currentCell], materialUnitDirection);
}

// Smooth barycentric evaluation of permanently baked L_surface impact relief (standalone queries without
// CrustalSurfaceState; engine queries already receive cellBakedImpactReliefMeters through surfaceElevationMeters).
[[nodiscard]] inline double evaluateBakedImpactReliefAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& unitDirection) noexcept {
    if (catalog.cellBakedImpactReliefMeters.size() != surfaceGrid.totalCellCount || surfaceGrid.totalCellCount == 0U) {
        return 0.0;
    }
    const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, unitDirection);
    return location.barycentricWeights[0U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[0U]]) +
           location.barycentricWeights[1U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[1U]]) +
           location.barycentricWeights[2U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[2U]]);
}

} // namespace derivean::simulation::crustalImpacts
