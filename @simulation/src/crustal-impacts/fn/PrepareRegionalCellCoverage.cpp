#include "crustal-impacts/fn/RegionalImpactCraterInternal.hpp"

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts::detail {

RegionalImpactCellCoverage collectRegionalImpactCellCoverage(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                             const core::Vector3Double& regionCenterUnit,
                                                             std::span<const core::Vector3Double> boundaryDirections,
                                                             std::uint32_t centerCellIndex) noexcept {
    RegionalImpactCellCoverage coverage{};
    bool uniqueCellOverflow = false;
    const auto insertUniqueCell = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= surfaceGrid.totalCellCount) {
            return;
        }
        for (std::uint32_t existing = 0U; existing < coverage.uniqueCellCount; ++existing) {
            if (coverage.uniqueRegionCells[existing] == cellIndex) {
                return;
            }
        }
        if (coverage.uniqueCellCount < coverage.uniqueRegionCells.size()) {
            coverage.uniqueRegionCells[coverage.uniqueCellCount++] = cellIndex;
        } else {
            uniqueCellOverflow = true;
        }
    };

    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t centerTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeCenterCell = centerCellIndex;
    const bool hasAuthoritativeDelaunay = !surfaceGrid.hierarchyNodes.empty() && !surfaceGrid.triangles.empty();
    if (hasAuthoritativeDelaunay) {
        const auto centerLocation = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, regionCenterUnit);
        centerTriangleIndex = centerLocation.triangleIndex;
        triangleHint = centerLocation.triangleIndex;
        authoritativeCenterCell = centerLocation.nearestCellIndex;
        coverage.centerTriangleVertices = centerLocation.vertexCellIndices;
        coverage.centerTriangleWeights = centerLocation.barycentricWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, regionCenterUnit, authoritativeCenterCell,
                                            coverage.centerTriangleVertices, coverage.centerTriangleWeights);
    }
    coverage.authoritativeCenterCell = authoritativeCenterCell;
    insertUniqueCell(authoritativeCenterCell);
    std::array<std::uint32_t, 3U> sortedCenterTriangle = coverage.centerTriangleVertices;
    std::sort(sortedCenterTriangle.begin(), sortedCenterTriangle.end());

    const auto isStrictlyInsideCenterCell = [&](const core::Vector3Double& queryDirection) noexcept -> bool {
        const double centerDot =
            core::computeDotProduct(queryDirection, surfaceGrid.cellDirections[authoritativeCenterCell]);
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[authoritativeCenterCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[authoritativeCenterCell][slot];
            if (neighbor < surfaceGrid.totalCellCount &&
                centerDot - core::computeDotProduct(queryDirection, surfaceGrid.cellDirections[neighbor]) <= 1.0e-9) {
                return false;
            }
        }
        return true;
    };

    coverage.samplePointCount = std::min<std::size_t>(boundaryDirections.size(), 8U);
    coverage.allPointsInSingleTriangle = (coverage.samplePointCount > 0U);
    coverage.allPointsStrictlyInCenterCell = (coverage.samplePointCount > 0U) &&
                                             surfaceGrid.cellPolygonVertexCounts.size() == surfaceGrid.totalCellCount &&
                                             surfaceGrid.cellNeighborIndices.size() == surfaceGrid.totalCellCount &&
                                             isStrictlyInsideCenterCell(regionCenterUnit);
    for (std::size_t pointIndex = 0U; pointIndex < coverage.samplePointCount; ++pointIndex) {
        std::uint32_t pointCell = authoritativeCenterCell;
        if (hasAuthoritativeDelaunay) {
            const auto pointLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                surfaceGrid, boundaryDirections[pointIndex], triangleHint);
            pointCell = pointLocation.nearestCellIndex;
            coverage.boundaryPointCells[pointIndex] = pointCell;
            coverage.boundaryPointVertices[pointIndex] = pointLocation.vertexCellIndices;
            coverage.boundaryPointWeights[pointIndex] = pointLocation.barycentricWeights;
            if (coverage.allPointsInSingleTriangle && pointLocation.triangleIndex != centerTriangleIndex) {
                coverage.allPointsInSingleTriangle = false;
            }
        } else {
            pointCell =
                locateNearestVoronoiCellFromHint(surfaceGrid, boundaryDirections[pointIndex], authoritativeCenterCell);
            coverage.boundaryPointCells[pointIndex] = pointCell;
            locateEnclosingDelaunayTriangleFast(surfaceGrid, boundaryDirections[pointIndex], pointCell,
                                                coverage.boundaryPointVertices[pointIndex],
                                                coverage.boundaryPointWeights[pointIndex]);
            if (coverage.allPointsInSingleTriangle) {
                std::array<std::uint32_t, 3U> sortedPointTriangle = coverage.boundaryPointVertices[pointIndex];
                std::sort(sortedPointTriangle.begin(), sortedPointTriangle.end());
                if (sortedPointTriangle != sortedCenterTriangle) {
                    coverage.allPointsInSingleTriangle = false;
                }
            }
        }
        if (coverage.allPointsStrictlyInCenterCell &&
            (pointCell != authoritativeCenterCell || !isStrictlyInsideCenterCell(boundaryDirections[pointIndex]))) {
            coverage.allPointsStrictlyInCenterCell = false;
        }
    }
    if (!coverage.allPointsStrictlyInCenterCell) {
        for (const std::uint32_t vertexCell : coverage.centerTriangleVertices) {
            insertUniqueCell(vertexCell);
        }
        for (std::size_t pointIndex = 0U; pointIndex < coverage.samplePointCount; ++pointIndex) {
            insertUniqueCell(coverage.boundaryPointCells[pointIndex]);
            for (const std::uint32_t vertexCell : coverage.boundaryPointVertices[pointIndex]) {
                insertUniqueCell(vertexCell);
            }
        }
    }
    coverage.valid = !uniqueCellOverflow;
    return coverage;
}

void gatherRegionalMacroCraters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                const RegionalImpactCellCoverage& coverage, const core::Vector3Double& regionCenterUnit,
                                double safeRegionRadiusMeters, double inversePlanetRadiusMeters,
                                double gravityMetersPerSecondSquared, RegionalImpactCraterSet& regionSetOut) {
    if (catalog.macroCraters.empty() || surfaceGrid.totalCellCount >= spatialIndex.macroCellOffsets.size()) {
        return;
    }
    std::array<std::uint32_t, 64U> seenMacroIndices{};
    std::uint32_t seenMacroCount = 0U;
    std::vector<std::uint32_t> overflowSeenMacroIndices;
    for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
        const std::uint32_t cellIndex = coverage.uniqueRegionCells[cellSlot];
        const std::uint32_t beginOffset = spatialIndex.macroCellOffsets[cellIndex];
        const std::uint32_t endOffset = spatialIndex.macroCellOffsets[cellIndex + 1U];
        for (std::uint32_t slot = beginOffset; slot < endOffset; ++slot) {
            const std::uint32_t craterIndex = spatialIndex.macroIndicesByCell[slot];
            if (craterIndex >= catalog.macroCraters.size()) {
                continue;
            }
            bool alreadySeen = false;
            for (std::uint32_t seen = 0U; seen < seenMacroCount; ++seen) {
                if (seenMacroIndices[seen] == craterIndex) {
                    alreadySeen = true;
                    break;
                }
            }
            if (!alreadySeen) {
                for (const std::uint32_t overflowIndex : overflowSeenMacroIndices) {
                    if (overflowIndex == craterIndex) {
                        alreadySeen = true;
                        break;
                    }
                }
            }
            if (alreadySeen) {
                continue;
            }
            if (seenMacroCount < seenMacroIndices.size()) {
                seenMacroIndices[seenMacroCount++] = craterIndex;
            } else {
                overflowSeenMacroIndices.push_back(craterIndex);
            }

            const auto& crater = catalog.macroCraters[craterIndex];
            const bool hasPrecomputedMacro = craterIndex < spatialIndex.preparedMacroCraters.size() &&
                                             spatialIndex.preparedMacroCraters[craterIndex].rimRadiusMeters > 0.0;
            const double outerBoundingRadiusMeters =
                hasPrecomputedMacro ? spatialIndex.preparedMacroCraters[craterIndex].outerBoundingRadiusMeters
                                    : computeCraterMaximumBoundingRadiusMeters(crater);
            if (!(outerBoundingRadiusMeters > 0.0)) {
                continue;
            }
            const double deltaX = regionCenterUnit.coordinateX - static_cast<double>(crater.centerDirectionX);
            const double deltaY = regionCenterUnit.coordinateY - static_cast<double>(crater.centerDirectionY);
            const double deltaZ = regionCenterUnit.coordinateZ - static_cast<double>(crater.centerDirectionZ);
            const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
            const double maximumArcRadians =
                (outerBoundingRadiusMeters + safeRegionRadiusMeters) * inversePlanetRadiusMeters;
            if (chordSquared >= maximumArcRadians * maximumArcRadians * 1.04) {
                continue;
            }
            const PreparedObliqueCraterGeometry geometry =
                hasPrecomputedMacro ? spatialIndex.preparedMacroCraters[craterIndex]
                                    : prepareObliqueCraterGeometry(crater, gravityMetersPerSecondSquared);
            appendRegionalCraterBound(regionSetOut.macroBounds, geometry, inversePlanetRadiusMeters);
            regionSetOut.macroCraters.push_back(PreparedRegionalCrater{
                .record = crater,
                .geometry = geometry,
                .burialFillMeters = static_cast<double>(crater.burialFillMeters),
            });
        }
    }
}

} // namespace derivean::simulation::crustalImpacts::detail
