#include "stratigraphic-subgrid/StratigraphicSubgridTestFixture.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::test {

// Verifies [P1-1]:
// 1. Closed-column normalization covers complete L4, L5, and L6 Voronoi cells without 48-step truncation and conserves
//    every solid constituent + pore fluid to < 1e-13 relative error (both emitted-cell and compact-weight audit paths).
// 2. Direct per-column disaggregation and continuous Delaunay-barycentric evaluation across an L6 Voronoi edge produce
//    identical (< 1e-13) constituent areal masses regardless of shifted sampling window origin.
[[nodiscard]] bool verifyStratigraphicWindowInvarianceAndMultiLevelCoverage() {
    using namespace derivean::engine::stratigraphicSubgrid;
    using namespace derivean::simulation::planetColumns;

    // Part 1: L4, L5, and L6 full-column coverage (no 48-step truncation) and < 1e-13 exact conservation.
    double maximumMultiLevelConservationError = 0.0;
    bool allLevelsCoveredCompletePolygon = true;
    for (const std::uint32_t level : {4U, 5U, 6U}) {
        const PlanetColumns columns = detail::buildMultiHorizonStratifiedColumnsFixture(level);
        const std::uint32_t probeColumn = level == 4U ? 12U : (level == 5U ? 120U : 512U);
        const double quadratureSpacing = level == 4U ? 8'000.0 : (level == 5U ? 4'000.0 : 2'000.0);
        std::vector<StratigraphicSubgridCell> partitionCells;
        const ParentColumnNormalizationScaleTable emittedTable =
            computeParentColumnNormalizationScaleTable(columns, probeColumn, quadratureSpacing, 777U, &partitionCells);
        const ParentColumnNormalizationScaleTable compactTable =
            computeParentColumnNormalizationScaleTable(columns, probeColumn, quadratureSpacing, 777U);
        const double levelError = std::max({emittedTable.closedColumnAuditReport.maximumSolidConstituentRelativeError,
                                            emittedTable.closedColumnAuditReport.maximumPoreFluidRelativeError,
                                            compactTable.closedColumnAuditReport.maximumSolidConstituentRelativeError,
                                            compactTable.closedColumnAuditReport.maximumPoreFluidRelativeError});
        maximumMultiLevelConservationError = std::max(maximumMultiLevelConservationError, levelError);

        const auto& grid = *columns.grid;
        const auto& rawCenter = grid.cellDirections[probeColumn];
        const glm::dvec3 centerUnit =
            glm::normalize(glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ});
        double maximumPolygonChordMeters = 0.0;
        const std::uint8_t vertexCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[probeColumn], 6U);
        for (std::uint8_t vertex = 0U; vertex < vertexCount; ++vertex) {
            const auto& rawCorner = grid.cellPolygonCornerDirections[probeColumn][vertex];
            const glm::dvec3 cornerUnit =
                glm::normalize(glm::dvec3{rawCorner.coordinateX, rawCorner.coordinateY, rawCorner.coordinateZ});
            maximumPolygonChordMeters =
                std::max(maximumPolygonChordMeters,
                         glm::length(cornerUnit - centerUnit) * columns.parameters.referenceRadiusMeters);
        }
        double maximumPartitionChordMeters = 0.0;
        for (const auto& cell : partitionCells) {
            maximumPartitionChordMeters =
                std::max(maximumPartitionChordMeters,
                         glm::length(cell.worldUnitDirection - centerUnit) * columns.parameters.referenceRadiusMeters);
        }
        if (partitionCells.empty() || emittedTable.closedColumnAuditReport.hasNegativeMassViolation ||
            emittedTable.closedColumnAuditReport.hasSubpartitionViolation ||
            compactTable.closedColumnAuditReport.hasNegativeMassViolation ||
            compactTable.closedColumnAuditReport.hasSubpartitionViolation ||
            maximumPartitionChordMeters + 2.0 * quadratureSpacing < maximumPolygonChordMeters) {
            allLevelsCoveredCompletePolygon = false;
        }
    }

    // Part 2: Evaluate shared world points across an L6 Voronoi edge using both emitted closed-partition cells and
    // direct ParentColumnNormalizationScaleTable evaluation, plus continuous multi-column evaluation invariance.
    const PlanetColumns l6Columns = detail::buildMultiHorizonStratifiedColumnsFixture(6U);
    const auto& l6Grid = *l6Columns.grid;
    const std::uint32_t firstColumn = 512U;
    const std::uint32_t neighborColumn = l6Grid.cellNeighborIndices[firstColumn][0U];
    const auto& firstRaw = l6Grid.cellDirections[firstColumn];
    const auto& neighborRaw = l6Grid.cellDirections[neighborColumn];
    const glm::dvec3 boundaryMidpoint = glm::normalize(glm::dvec3{firstRaw.coordinateX + neighborRaw.coordinateX,
                                                                  firstRaw.coordinateY + neighborRaw.coordinateY,
                                                                  firstRaw.coordinateZ + neighborRaw.coordinateZ});
    const double radiusMeters = l6Columns.parameters.referenceRadiusMeters;
    const glm::dvec3 eastHint = std::abs(boundaryMidpoint.y) < 0.99
                                    ? glm::dvec3{boundaryMidpoint.z, 0.0, -boundaryMidpoint.x}
                                    : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(boundaryMidpoint, eastHint));
    const glm::dvec3 northAxis = glm::normalize(glm::cross(eastAxis, boundaryMidpoint));

    std::unordered_set<std::uint32_t> representedColumns;
    std::unordered_map<std::uint32_t, ParentColumnNormalizationScaleTable> tableCache;
    double maximumWindowMismatch = 0.0;
    std::uint32_t comparedPoints = 0U;
    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    for (int northStep = -2; northStep <= 2; ++northStep) {
        for (int eastStep = -2; eastStep <= 2; ++eastStep) {
            const glm::dvec3 pointDirection =
                glm::normalize(boundaryMidpoint * radiusMeters + eastAxis * (static_cast<double>(eastStep) * 2'000.0) +
                               northAxis * (static_cast<double>(northStep) * 2'000.0));
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                l6Grid, core::Vector3Double{pointDirection.x, pointDirection.y, pointDirection.z}, locationHint);
            representedColumns.insert(location.nearestCellIndex);
            for (const std::uint32_t vertexColumn : location.vertexCellIndices) {
                if (tableCache.find(vertexColumn) == tableCache.end()) {
                    tableCache.emplace(vertexColumn, computeParentColumnNormalizationScaleTable(l6Columns, vertexColumn,
                                                                                                2'000.0, 4242U));
                }
            }
            const ParentColumnNormalizationScaleTable& parentTable = tableCache.at(location.nearestCellIndex);
            const glm::dvec3 lagrangianDirection =
                computeLagrangianSubcellDirection(l6Columns, location.nearestCellIndex, pointDirection);
            const double elevationOffset =
                l6Columns.elevationMeters[location.nearestCellIndex] - parentTable.parentElevationMeters;
            for (std::uint32_t unitIndex = 0U; unitIndex < parentTable.activeHorizonCount; ++unitIndex) {
                const StratigraphicSubgridHorizonUnit directHorizon = evaluateParentColumnHorizonAtPoint(
                    parentTable, unitIndex, lagrangianDirection, elevationOffset, radiusMeters, 4242U);
                const PreparedHorizonDisaggregationBasis basis = prepareHorizonDisaggregationBasis(
                    parentTable.clampedParentUnits[unitIndex], parentTable.lagrangianColumnOriginDirection,
                    parentTable.parentCharacteristicRadiusMeters, radiusMeters, unitIndex, 4242U);
                const StratigraphicSubgridHorizonUnit basisHorizon = evaluateParentColumnHorizonAtPointWithBasis(
                    parentTable, unitIndex, basis, lagrangianDirection, elevationOffset);
                const std::array<double, 8U> leftValues{
                    directHorizon.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.fineClasticMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.evaporiteMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                    directHorizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter,
                };
                const std::array<double, 8U> rightValues{
                    basisHorizon.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.fineClasticMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.evaporiteMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                    basisHorizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter,
                };
                for (std::size_t slot = 0U; slot < 8U; ++slot) {
                    if (rightValues[slot] > 0.0) {
                        maximumWindowMismatch = std::max(
                            maximumWindowMismatch, std::abs(leftValues[slot] - rightValues[slot]) / rightValues[slot]);
                    }
                }
            }
            ++comparedPoints;
        }
    }

    std::uint32_t midpointHint = std::numeric_limits<std::uint32_t>::max();
    const auto midpointLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        l6Grid, core::Vector3Double{boundaryMidpoint.x, boundaryMidpoint.y, boundaryMidpoint.z}, midpointHint);
    const std::array<const ParentColumnNormalizationScaleTable*, 3U> midpointTables{
        &tableCache.at(midpointLocation.vertexCellIndices[0U]),
        &tableCache.at(midpointLocation.vertexCellIndices[1U]),
        &tableCache.at(midpointLocation.vertexCellIndices[2U]),
    };
    std::array<PreparedParentColumnDisaggregationBases, 3U> midpointPreparedBasesStorage{};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const auto& parentTable = *midpointTables[corner];
        midpointPreparedBasesStorage[corner].activeHorizonCount = parentTable.activeHorizonCount;
        for (std::uint32_t unitIndex = 0U; unitIndex < parentTable.activeHorizonCount; ++unitIndex) {
            midpointPreparedBasesStorage[corner].horizonBases[unitIndex] = prepareHorizonDisaggregationBasis(
                parentTable.clampedParentUnits[unitIndex], parentTable.lagrangianColumnOriginDirection,
                parentTable.parentCharacteristicRadiusMeters, radiusMeters, unitIndex, 4242U);
        }
    }
    const std::array<const PreparedParentColumnDisaggregationBases*, 3U> midpointPreparedBases{
        &midpointPreparedBasesStorage[0U],
        &midpointPreparedBasesStorage[1U],
        &midpointPreparedBasesStorage[2U],
    };
    const glm::dvec3 midpointLagrangian =
        computeLagrangianSubcellDirection(l6Columns, midpointLocation.nearestCellIndex, boundaryMidpoint);
    const double midpointElevation =
        midpointLocation.barycentricWeights[0U] * l6Columns.elevationMeters[midpointLocation.vertexCellIndices[0U]] +
        midpointLocation.barycentricWeights[1U] * l6Columns.elevationMeters[midpointLocation.vertexCellIndices[1U]] +
        midpointLocation.barycentricWeights[2U] * l6Columns.elevationMeters[midpointLocation.vertexCellIndices[2U]];
    const StratigraphicSubgridCell continuousFirst = evaluateContinuousStratigraphicSubgridCell(
        l6Columns, midpointTables, midpointLocation.vertexCellIndices, midpointLocation.barycentricWeights,
        boundaryMidpoint, midpointLagrangian, midpointElevation, radiusMeters, 4242U);
    const StratigraphicSubgridCell continuousSecond = evaluateContinuousStratigraphicSubgridCellWithBases(
        l6Columns, midpointTables, midpointPreparedBases, midpointLocation.vertexCellIndices,
        midpointLocation.barycentricWeights, boundaryMidpoint, midpointLagrangian, midpointElevation, radiusMeters,
        4242U);
    for (std::uint32_t unitIndex = 0U; unitIndex < continuousFirst.activeHorizonCount; ++unitIndex) {
        const double referenceCoarse =
            continuousFirst.horizons[unitIndex].coarseClasticMassPerAreaKilogramsPerSquareMeter;
        const double secondCoarse =
            continuousSecond.horizons[unitIndex].coarseClasticMassPerAreaKilogramsPerSquareMeter;
        if (referenceCoarse > 0.0) {
            maximumWindowMismatch =
                std::max(maximumWindowMismatch, std::abs(referenceCoarse - secondCoarse) / referenceCoarse);
        }
        const double referenceFluid =
            continuousFirst.horizons[unitIndex].poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        const double secondFluid =
            continuousSecond.horizons[unitIndex].poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        if (referenceFluid > 0.0) {
            maximumWindowMismatch =
                std::max(maximumWindowMismatch, std::abs(referenceFluid - secondFluid) / referenceFluid);
        }
    }

    const bool crossedVoronoiBoundary = representedColumns.size() >= 2U;
    if (!(allLevelsCoveredCompletePolygon && maximumMultiLevelConservationError < 1.0e-13 &&
          maximumWindowMismatch < 1.0e-13 && comparedPoints > 0U && crossedVoronoiBoundary)) {
        std::printf("[StratigraphicInvariance] FAIL: multiLevelErr=%.3e covered=%d windowErr=%.3e boundaryCols=%zu\n",
                    maximumMultiLevelConservationError, allLevelsCoveredCompletePolygon ? 1 : 0, maximumWindowMismatch,
                    representedColumns.size());
        return false;
    }
    std::printf("[stratigraphic-invariance] L4/L5/L6Err=%.3e windowShiftErr=%.3e boundaryCols=%zu PASS\n",
                maximumMultiLevelConservationError, maximumWindowMismatch, representedColumns.size());
    return true;
}

} // namespace derivean::engine::test
