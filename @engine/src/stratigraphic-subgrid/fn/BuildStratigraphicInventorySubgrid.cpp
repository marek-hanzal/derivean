#include "stratigraphic-subgrid/fn/BuildStratigraphicInventorySubgrid.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/InternalSubgridConservation.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

[[nodiscard]] double interpolateDelaunayElevation(
    const simulation::planetColumns::PlanetColumns& columns,
    const world::voronoiSphere::DelaunayBarycentricLocation& location) noexcept {
    double interpolatedElevation = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertexColumn = location.vertexCellIndices[corner];
        if (vertexColumn < columns.elevationMeters.size()) {
            interpolatedElevation += location.barycentricWeights[corner] * columns.elevationMeters[vertexColumn];
        }
    }
    return interpolatedElevation;
}

} // namespace

StratigraphicInventorySubgrid buildRegionalStratigraphicSubgrid(const simulation::planetColumns::PlanetColumns& columns,
                                                                const glm::dvec3& centerOriginDirection,
                                                                const StratigraphicSubgridBuildParameters& parameters) {
    StratigraphicInventorySubgrid subgrid{};
    if (!columns.grid || columns.columnCount() == 0U || columns.stratigraphy.activeUnitCount.empty()) {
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
    const auto populateRow = [&](std::size_t rowIndex) noexcept {
        const double localNorthMeters = static_cast<double>(rowIndex) * spacingMeters - halfSpanMeters;
        std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const double localEastMeters = static_cast<double>(columnIndex) * spacingMeters - halfSpanMeters;
            const glm::dvec3 worldDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                upUnit * radiusMeters + eastUnit * localEastMeters + northUnit * localNorthMeters, upUnit);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *columns.grid, core::Vector3Double{worldDirection.x, worldDirection.y, worldDirection.z}, hintTriangle);
            const std::size_t flatIndex = rowIndex * static_cast<std::size_t>(gridSide) + columnIndex;
            StratigraphicSubgridCell& cell = subgrid.cells[flatIndex];
            cell.parentColumnIndex = location.nearestCellIndex;
            cell.subcellAreaSquareMeters = cellAreaSquareMeters;
            cell.worldUnitDirection = worldDirection;
            cell.lagrangianMaterialOriginDirection =
                computeLagrangianSubcellDirection(columns, location.nearestCellIndex, worldDirection);
            cell.referenceElevationMeters = interpolateDelaunayElevation(columns, location);
        }
    };

    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
        parameters.workQueue->runBatch(gridSide, populateRow);
    } else {
        for (std::size_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            populateRow(rowIndex);
        }
    }

    std::vector<detail::ParentColumnCellGroup> groups;
    for (std::uint32_t cellIndex = 0U; cellIndex < subgrid.cells.size(); ++cellIndex) {
        const std::uint32_t parentColumn = subgrid.cells[cellIndex].parentColumnIndex;
        auto iterator =
            std::find_if(groups.begin(), groups.end(), [&](const detail::ParentColumnCellGroup& existing) noexcept {
                return existing.parentColumnIndex == parentColumn;
            });
        if (iterator == groups.end()) {
            groups.push_back(
                detail::ParentColumnCellGroup{.parentColumnIndex = parentColumn, .subcellIndices = {cellIndex}});
        } else {
            iterator->subcellIndices.push_back(cellIndex);
        }
    }
    std::sort(groups.begin(), groups.end(),
              [](const detail::ParentColumnCellGroup& left, const detail::ParentColumnCellGroup& right) noexcept {
                  return left.parentColumnIndex < right.parentColumnIndex;
              });

    detail::finalizeGroupsConservatively(columns, groups, radiusMeters, subgrid.worldSeed, false, parameters.workQueue,
                                         subgrid);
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

    std::vector<std::uint32_t> uniqueColumns(parentColumnIndices.begin(), parentColumnIndices.end());
    std::sort(uniqueColumns.begin(), uniqueColumns.end());
    uniqueColumns.erase(std::unique(uniqueColumns.begin(), uniqueColumns.end()), uniqueColumns.end());

    std::vector<detail::ParentColumnCellGroup> groups;
    groups.reserve(uniqueColumns.size());
    for (const std::uint32_t columnIndex : uniqueColumns) {
        if (columnIndex >= columns.columnCount()) {
            continue;
        }
        const auto& rawDirection = columns.grid->cellDirections[columnIndex];
        const glm::dvec3 centerUnit = brittleDiscontinuity::normalizeDirectionOrFallback(
            glm::dvec3{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ},
            glm::dvec3{0.0, 1.0, 0.0});
        const double columnArea = columns.grid->cellAreasSquareMeters[columnIndex];
        const double searchRadiusMeters = 1.65 * std::sqrt(std::max(columnArea, 1.0) / std::numbers::pi);
        const auto halfSteps = static_cast<std::int32_t>(
            std::clamp<std::int64_t>(static_cast<std::int64_t>(std::ceil(searchRadiusMeters / spacingMeters)), 2, 48));

        glm::dvec3 eastUnit{};
        glm::dvec3 northUnit{};
        glm::dvec3 upUnit{};
        const glm::dvec3 eastHint =
            std::abs(centerUnit.y) < 0.99 ? glm::dvec3{centerUnit.z, 0.0, -centerUnit.x} : glm::dvec3{1.0, 0.0, 0.0};
        brittleDiscontinuity::buildRightHandedTangentBasis(centerUnit, eastHint, eastUnit, northUnit, upUnit);

        detail::ParentColumnCellGroup group{.parentColumnIndex = columnIndex, .subcellIndices = {}};
        std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();
        for (std::int32_t rowOffset = -halfSteps; rowOffset <= halfSteps; ++rowOffset) {
            for (std::int32_t columnOffset = -halfSteps; columnOffset <= halfSteps; ++columnOffset) {
                const glm::dvec3 candidateDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                    upUnit * radiusMeters + eastUnit * (static_cast<double>(columnOffset) * spacingMeters) +
                        northUnit * (static_cast<double>(rowOffset) * spacingMeters),
                    upUnit);
                const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                    *columns.grid,
                    core::Vector3Double{candidateDirection.x, candidateDirection.y, candidateDirection.z},
                    hintTriangle);
                if (location.nearestCellIndex != columnIndex) {
                    continue;
                }
                const auto nextIndex = static_cast<std::uint32_t>(subgrid.cells.size());
                subgrid.cells.push_back(StratigraphicSubgridCell{
                    .parentColumnIndex = columnIndex,
                    .subcellAreaSquareMeters = spacingMeters * spacingMeters,
                    .worldUnitDirection = candidateDirection,
                    .lagrangianMaterialOriginDirection =
                        computeLagrangianSubcellDirection(columns, columnIndex, candidateDirection),
                    .referenceElevationMeters = interpolateDelaunayElevation(columns, location),
                });
                group.subcellIndices.push_back(nextIndex);
            }
        }
        if (group.subcellIndices.empty()) {
            const auto nextIndex = static_cast<std::uint32_t>(subgrid.cells.size());
            subgrid.cells.push_back(StratigraphicSubgridCell{
                .parentColumnIndex = columnIndex,
                .subcellAreaSquareMeters = columnArea,
                .worldUnitDirection = centerUnit,
                .lagrangianMaterialOriginDirection =
                    computeLagrangianSubcellDirection(columns, columnIndex, centerUnit),
                .referenceElevationMeters =
                    columnIndex < columns.elevationMeters.size() ? columns.elevationMeters[columnIndex] : 0.0,
            });
            group.subcellIndices.push_back(nextIndex);
        }
        groups.push_back(std::move(group));
    }

    detail::finalizeGroupsConservatively(columns, groups, radiusMeters, subgrid.worldSeed, true, workQueue, subgrid);
    return subgrid;
}

} // namespace derivean::engine::stratigraphicSubgrid
