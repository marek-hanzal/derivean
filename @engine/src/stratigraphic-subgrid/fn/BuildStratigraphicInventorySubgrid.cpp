#include "stratigraphic-subgrid/fn/BuildStratigraphicInventorySubgrid.hpp"

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/InternalSubgridConservationAudit.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

void mergeConservationReport(StratigraphicSubgridConservationReport& target,
                             const StratigraphicSubgridConservationReport& source) noexcept {
    target.maximumSolidConstituentRelativeError =
        std::max(target.maximumSolidConstituentRelativeError, source.maximumSolidConstituentRelativeError);
    target.maximumPoreFluidRelativeError =
        std::max(target.maximumPoreFluidRelativeError, source.maximumPoreFluidRelativeError);
    target.verifiedColumnCount += source.verifiedColumnCount;
    target.verifiedHorizonCount += source.verifiedHorizonCount;
    target.hasNegativeMassViolation = target.hasNegativeMassViolation || source.hasNegativeMassViolation;
    target.hasSubpartitionViolation = target.hasSubpartitionViolation || source.hasSubpartitionViolation;
}

} // namespace

StratigraphicInventorySubgrid buildRegionalStratigraphicSubgrid(const simulation::planetColumns::PlanetColumns& columns,
                                                                const glm::dvec3& centerOriginDirection,
                                                                const StratigraphicSubgridBuildParameters& parameters) {
    StratigraphicInventorySubgrid subgrid{};
    if (!columns.grid || columns.columnCount() == 0U || columns.stratigraphy.activeUnitCount.empty() ||
        columns.stratigraphy.layers.empty()) {
        return subgrid;
    }

    const double radiusMeters =
        std::max(columns.parameters.referenceRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const double spacingMeters = std::max(parameters.cellSpacingMeters, minimumSubgridCellSpacingMeters);
    const double spanMeters = std::max(parameters.windowSpanMeters, minimumSubgridWindowSpanMeters);
    const auto gridSide = static_cast<std::uint32_t>(
        std::clamp<std::int64_t>(static_cast<std::int64_t>(std::ceil(spanMeters / spacingMeters)) + 1,
                                 minimumSubgridSideCells, maximumSubgridSideCells));

    glm::dvec3 eastUnit{};
    glm::dvec3 northUnit{};
    glm::dvec3 upUnit{};
    const glm::dvec3 normalizedCenter =
        brittleDiscontinuity::normalizeDirectionOrFallback(centerOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 eastHint = std::abs(normalizedCenter.y) < 0.99
                                    ? glm::dvec3{normalizedCenter.z, 0.0, -normalizedCenter.x}
                                    : glm::dvec3{1.0, 0.0, 0.0};
    brittleDiscontinuity::buildRightHandedTangentBasis(normalizedCenter, eastHint, eastUnit, northUnit, upUnit);

    subgrid.gridSide = gridSide;
    subgrid.cellSpacingMeters = spacingMeters;
    subgrid.planetRadiusMeters = radiusMeters;
    subgrid.centerOriginDirection = upUnit;
    subgrid.eastUnitDirection = eastUnit;
    subgrid.northUnitDirection = northUnit;
    subgrid.radialUpUnitDirection = upUnit;
    subgrid.worldSeed = parameters.worldSeed != 0U ? parameters.worldSeed : columns.parameters.seed;
    subgrid.sourceColumnsRevision = columns.revision;
    subgrid.isClosedColumnPartition = false;
    subgrid.cells.resize(static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide));

    const double halfSpanMeters = 0.5 * static_cast<double>(gridSide - 1U) * spacingMeters;
    const double cellAreaSquareMeters = spacingMeters * spacingMeters;
    const auto locateRow = [&](std::size_t rowIndex) noexcept {
        const double localNorthMeters = static_cast<double>(rowIndex) * spacingMeters - halfSpanMeters;
        std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const double localEastMeters = static_cast<double>(columnIndex) * spacingMeters - halfSpanMeters;
            const glm::dvec3 worldDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                upUnit * radiusMeters + eastUnit * localEastMeters + northUnit * localNorthMeters, upUnit);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *columns.grid, core::Vector3Double{worldDirection.x, worldDirection.y, worldDirection.z}, hintTriangle);
            StratigraphicSubgridCell& cell = subgrid.cells[rowIndex * static_cast<std::size_t>(gridSide) + columnIndex];
            cell.parentColumnIndex = location.nearestCellIndex;
            cell.subcellAreaSquareMeters = cellAreaSquareMeters;
            cell.worldUnitDirection = worldDirection;
            cell.lagrangianMaterialOriginDirection =
                computeLagrangianSubcellDirection(columns, location.nearestCellIndex, worldDirection);
            cell.referenceElevationMeters = detail::interpolateDelaunayColumnElevation(columns, location);
        }
    };
    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
        parameters.workQueue->runBatch(gridSide, locateRow);
    } else {
        for (std::size_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            locateRow(rowIndex);
        }
    }

    // Collect every unique parent Voronoi column touched by the window and compute its full-parent-column
    // normalization table alpha_{c,u,C} so m_{c,u}(x) is strictly invariant to window size and shifts.
    std::vector<std::uint32_t> uniqueColumns;
    uniqueColumns.reserve(subgrid.cells.size());
    for (const auto& cell : subgrid.cells) {
        uniqueColumns.push_back(cell.parentColumnIndex);
    }
    std::sort(uniqueColumns.begin(), uniqueColumns.end());
    uniqueColumns.erase(std::unique(uniqueColumns.begin(), uniqueColumns.end()), uniqueColumns.end());

    std::vector<ParentColumnNormalizationScaleTable> scaleTables(uniqueColumns.size());
    const auto computeColumnTable = [&](std::size_t index) {
        scaleTables[index] =
            computeParentColumnNormalizationScaleTable(columns, uniqueColumns[index], spacingMeters, subgrid.worldSeed);
    };
    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U && uniqueColumns.size() > 1U) {
        parameters.workQueue->runBatch(uniqueColumns.size(), computeColumnTable);
    } else {
        for (std::size_t index = 0U; index < uniqueColumns.size(); ++index) {
            computeColumnTable(index);
        }
    }

    subgrid.representedParentColumns = uniqueColumns;
    std::vector<PreparedParentColumnDisaggregationBases> preparedBases(uniqueColumns.size());
    for (std::size_t index = 0U; index < uniqueColumns.size(); ++index) {
        preparedBases[index] =
            prepareParentColumnDisaggregationBases(scaleTables[index], radiusMeters, subgrid.worldSeed);
        mergeConservationReport(subgrid.conservationReport, scaleTables[index].closedColumnAuditReport);
    }

    const auto findColumnTableIndex = [&](std::uint32_t parentColumnIndex) noexcept -> std::size_t {
        const std::size_t count = uniqueColumns.size();
        if (count <= 16U) {
            for (std::size_t index = 0U; index < count; ++index) {
                if (uniqueColumns[index] == parentColumnIndex) {
                    return index;
                }
            }
            return count;
        }
        const auto iterator = std::lower_bound(uniqueColumns.begin(), uniqueColumns.end(), parentColumnIndex);
        return (iterator != uniqueColumns.end() && *iterator == parentColumnIndex)
                   ? static_cast<std::size_t>(iterator - uniqueColumns.begin())
                   : count;
    };

    const auto evaluateCellRow = [&](std::size_t rowIndex) noexcept {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            StratigraphicSubgridCell& cell = subgrid.cells[rowIndex * static_cast<std::size_t>(gridSide) + columnIndex];
            const std::size_t tableIndex = findColumnTableIndex(cell.parentColumnIndex);
            if (tableIndex >= uniqueColumns.size()) {
                continue;
            }
            const ParentColumnNormalizationScaleTable& table = scaleTables[tableIndex];
            const PreparedParentColumnDisaggregationBases& columnBases = preparedBases[tableIndex];
            cell.activeHorizonCount = table.activeHorizonCount;
            const double elevationOffset = cell.referenceElevationMeters - table.parentElevationMeters;
            for (std::uint32_t unitIndex = 0U; unitIndex < table.activeHorizonCount; ++unitIndex) {
                cell.horizons[unitIndex] = evaluateParentColumnHorizonAtPointWithBasis(
                    table, unitIndex, columnBases.horizonBases[unitIndex], cell.lagrangianMaterialOriginDirection,
                    elevationOffset);
            }
        }
    };
    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
        parameters.workQueue->runBatch(gridSide, evaluateCellRow);
    } else {
        for (std::size_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            evaluateCellRow(rowIndex);
        }
    }
    return subgrid;
}

StratigraphicInventorySubgrid buildClosedColumnStratigraphicPartition(
    const simulation::planetColumns::PlanetColumns& columns, std::span<const std::uint32_t> parentColumnIndices,
    double targetSubcellSpacingMeters, std::uint64_t worldSeed, core::WorkQueue* workQueue) {
    StratigraphicInventorySubgrid subgrid{};
    if (!columns.grid || columns.columnCount() == 0U || columns.stratigraphy.activeUnitCount.empty() ||
        parentColumnIndices.empty()) {
        return subgrid;
    }
    const double radiusMeters =
        std::max(columns.parameters.referenceRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const double spacingMeters = std::max(targetSubcellSpacingMeters, minimumSubgridCellSpacingMeters);
    subgrid.cellSpacingMeters = spacingMeters;
    subgrid.planetRadiusMeters = radiusMeters;
    subgrid.worldSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed;
    subgrid.sourceColumnsRevision = columns.revision;
    subgrid.isClosedColumnPartition = true;

    std::vector<std::uint32_t> uniqueColumns;
    uniqueColumns.reserve(parentColumnIndices.size());
    for (const std::uint32_t columnIndex : parentColumnIndices) {
        if (columnIndex < columns.columnCount()) {
            uniqueColumns.push_back(columnIndex);
        }
    }
    std::sort(uniqueColumns.begin(), uniqueColumns.end());
    uniqueColumns.erase(std::unique(uniqueColumns.begin(), uniqueColumns.end()), uniqueColumns.end());

    std::vector<ParentColumnNormalizationScaleTable> scaleTables(uniqueColumns.size());
    std::vector<std::vector<StratigraphicSubgridCell>> perColumnCells(uniqueColumns.size());
    const auto computePartition = [&](std::size_t index) {
        scaleTables[index] = computeParentColumnNormalizationScaleTable(columns, uniqueColumns[index], spacingMeters,
                                                                        subgrid.worldSeed, &perColumnCells[index]);
    };
    if (workQueue != nullptr && workQueue->threadCount() > 1U && uniqueColumns.size() > 1U) {
        workQueue->runBatch(uniqueColumns.size(), computePartition);
    } else {
        for (std::size_t index = 0U; index < uniqueColumns.size(); ++index) {
            computePartition(index);
        }
    }

    subgrid.representedParentColumns = uniqueColumns;
    std::size_t totalCells = 0U;
    for (const auto& columnCells : perColumnCells) {
        totalCells += columnCells.size();
    }
    subgrid.cells.reserve(totalCells);
    for (std::size_t index = 0U; index < uniqueColumns.size(); ++index) {
        mergeConservationReport(subgrid.conservationReport, scaleTables[index].closedColumnAuditReport);
        subgrid.cells.insert(subgrid.cells.end(), perColumnCells[index].begin(), perColumnCells[index].end());
    }
    return subgrid;
}

} // namespace derivean::engine::stratigraphicSubgrid
