#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {
namespace {

using namespace derivean::engine::stratifiedContinuum;

[[nodiscard]] double evaluateQuinticWeight(double normalizedDistance) noexcept {
    const double clamped = std::clamp(normalizedDistance, 0.0, 1.0);
    return clamped * clamped * clamped * (clamped * (clamped * 6.0 - 15.0) + 10.0);
}

[[nodiscard]] double computeColumnPerimeterWeight(const StratifiedMatterVolumeTile& tile, double localEastMeters,
                                                  double localNorthMeters) noexcept {
    const double widthMeters = static_cast<double>(tile.volume.columnCountEast) * tile.volume.columnSpacingMeters;
    const double depthMeters = static_cast<double>(tile.volume.columnCountNorth) * tile.volume.columnSpacingMeters;
    const double minimumEdgeDistance = std::min({localEastMeters - tile.volume.originEastMeters,
                                                 (tile.volume.originEastMeters + widthMeters) - localEastMeters,
                                                 localNorthMeters - tile.volume.originNorthMeters,
                                                 (tile.volume.originNorthMeters + depthMeters) - localNorthMeters});
    if (!(minimumEdgeDistance > 0.0)) {
        return 0.0;
    }
    return tile.edgeBlendMarginMeters > 1.0e-6 ? evaluateQuinticWeight(minimumEdgeDistance / tile.edgeBlendMarginMeters)
                                               : 1.0;
}

[[nodiscard]] glm::dvec3 resolveSurfaceFlowCellDirectionUnit(const surfaceFlowPatch::LocalSurfaceFlowPatch& patch,
                                                             std::size_t cellIndex) noexcept {
    if (cellIndex < patch.cellDirectionsUnit.size()) {
        const glm::dvec3 stored = patch.cellDirectionsUnit[cellIndex];
        const double length = glm::length(stored);
        if (std::isfinite(length) && length > 1.0e-12) {
            return stored / length;
        }
    }
    const std::uint32_t side = std::max<std::uint32_t>(patch.gridSideCells, 1U);
    const double halfExtentMeters = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const auto eastIndex = static_cast<std::uint32_t>(cellIndex % side);
    const auto southIndex = static_cast<std::uint32_t>(cellIndex / side);
    const double offsetEastMeters =
        -halfExtentMeters + (static_cast<double>(eastIndex) + 0.5) * patch.cellSpacingMeters;
    const double offsetSouthMeters =
        -halfExtentMeters + (static_cast<double>(southIndex) + 0.5) * patch.cellSpacingMeters;
    const double safeRadiusMeters = std::max(patch.planetRadiusMeters, 1.0);
    return glm::normalize(patch.centerDirectionUnit + (offsetEastMeters / safeRadiusMeters) * patch.eastAxisUnit +
                          (offsetSouthMeters / safeRadiusMeters) * patch.southAxisUnit);
}

} // namespace

MultiTileSurfaceFlowPartition buildMultiTileSurfaceFlowPartition(
    std::span<const std::shared_ptr<const StratifiedMatterVolumeTile>> tiles,
    const surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch, core::WorkQueue* workQueue) {
    MultiTileSurfaceFlowPartition partition{};
    if (tiles.empty() || activeSurfaceFlowPatch == nullptr || !activeSurfaceFlowPatch->sharedGraph ||
        activeSurfaceFlowPatch->gridSideCells == 0U || !(activeSurfaceFlowPatch->cellSpacingMeters > 0.0) ||
        !(activeSurfaceFlowPatch->planetRadiusMeters > 0.0)) {
        return partition;
    }
    const auto& patch = *activeSurfaceFlowPatch;
    const std::size_t flowCellCount = patch.state.cells.size();
    const std::size_t expectedCells =
        static_cast<std::size_t>(patch.gridSideCells) * static_cast<std::size_t>(patch.gridSideCells);
    if (flowCellCount == 0U || flowCellCount != expectedCells ||
        patch.sharedGraph->cellAreasSquareMeters.size() != flowCellCount) {
        return partition;
    }

    const std::size_t tileCount = tiles.size();
    partition.columnToFlowCellByTile.resize(tileCount);
    partition.flowCellShareByTile.assign(tileCount, std::vector<double>(flowCellCount, 0.0));
    partition.cellCoveredByAnyTile.assign(flowCellCount, 0U);
    partition.carrierFluidPropertyRowIndex = patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                                                 ? aqueousCarrierFluidRowIndex
                                                 : silicateMeltCarrierFluidRowIndex;

    const double patchHalfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    std::vector<std::vector<double>> centerWeightsByTile(tileCount, std::vector<double>(flowCellCount, 0.0));
    std::vector<std::vector<double>> fallbackWeightsByTile(tileCount, std::vector<double>(flowCellCount, 0.0));

    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *tiles[tileIndex];
        const std::size_t columnCount = static_cast<std::size_t>(tile.volume.columnCountEast) *
                                        static_cast<std::size_t>(tile.volume.columnCountNorth);
        auto& columnMap = partition.columnToFlowCellByTile[tileIndex];
        columnMap.assign(columnCount, invalidCoupledSurfaceFlowCellIndex);
        if (!tile.active || columnCount == 0U || !(tile.planetRadiusMeters > 0.0)) {
            continue;
        }
        std::vector<double> columnWeightSumByCell(flowCellCount, 0.0);
        std::vector<std::uint32_t> columnCountByCell(flowCellCount, 0U);
        std::vector<double> columnWeightByColumn(columnCount, 0.0);
        const double inverseTileRadius = 1.0 / tile.planetRadiusMeters;

        stratifiedContinuum::detail::runDeterministicIndexBatch(
            tile.volume.columnCountNorth, workQueue, [&](std::size_t northRow) {
                const auto northIndex = static_cast<std::uint32_t>(northRow);
                const double columnNorthMeters =
                    tile.volume.originNorthMeters +
                    (static_cast<double>(northIndex) + 0.5) * tile.volume.columnSpacingMeters;
                const double offsetNorthMeters =
                    columnNorthMeters - (tile.volume.originNorthMeters + tile.halfExtentNorthMeters);
                for (std::uint32_t eastIndex = 0U; eastIndex < tile.volume.columnCountEast; ++eastIndex) {
                    const double columnEastMeters =
                        tile.volume.originEastMeters +
                        (static_cast<double>(eastIndex) + 0.5) * tile.volume.columnSpacingMeters;
                    const double offsetEastMeters =
                        columnEastMeters - (tile.volume.originEastMeters + tile.halfExtentEastMeters);
                    const glm::dvec3 columnDirection = glm::normalize(
                        tile.centerDirectionUnit + (offsetEastMeters * inverseTileRadius) * tile.eastAxisUnit +
                        (offsetNorthMeters * inverseTileRadius) * tile.northAxisUnit);
                    const double alignment = glm::dot(columnDirection, patch.centerDirectionUnit);
                    if (!(alignment > 0.5)) {
                        continue;
                    }
                    const double scaleMeters = patch.planetRadiusMeters / alignment;
                    const double patchEastMeters = scaleMeters * glm::dot(columnDirection, patch.eastAxisUnit);
                    const double patchSouthMeters = scaleMeters * glm::dot(columnDirection, patch.southAxisUnit);
                    const auto flowEast = static_cast<std::int64_t>(
                        std::floor((patchEastMeters + patchHalfExtentMeters) / patch.cellSpacingMeters));
                    const auto flowSouth = static_cast<std::int64_t>(
                        std::floor((patchSouthMeters + patchHalfExtentMeters) / patch.cellSpacingMeters));
                    if (flowEast < 0 || flowSouth < 0 || flowEast >= static_cast<std::int64_t>(patch.gridSideCells) ||
                        flowSouth >= static_cast<std::int64_t>(patch.gridSideCells)) {
                        continue;
                    }
                    const auto mappedCell = static_cast<std::uint32_t>(
                        static_cast<std::size_t>(flowSouth) * static_cast<std::size_t>(patch.gridSideCells) +
                        static_cast<std::size_t>(flowEast));
                    const std::size_t columnIndex =
                        static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(tile.volume.columnCountEast) +
                        static_cast<std::size_t>(eastIndex);
                    columnMap[columnIndex] = mappedCell;
                    columnWeightByColumn[columnIndex] =
                        computeColumnPerimeterWeight(tile, columnEastMeters, columnNorthMeters);
                }
            });
        for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t mappedCell = columnMap[columnIndex];
            if (mappedCell != invalidCoupledSurfaceFlowCellIndex) {
                columnWeightSumByCell[mappedCell] += columnWeightByColumn[columnIndex];
                ++columnCountByCell[mappedCell];
            }
        }

        for (std::size_t cellIndex = 0U; cellIndex < flowCellCount; ++cellIndex) {
            const glm::dvec3 cellDirection = resolveSurfaceFlowCellDirectionUnit(patch, cellIndex);
            glm::dvec2 localMeters{0.0, 0.0};
            double centerBlendWeight = 0.0;
            if (projectDirectionToStratifiedTileMeters(tile, cellDirection, localMeters, centerBlendWeight) &&
                centerBlendWeight > 0.0) {
                centerWeightsByTile[tileIndex][cellIndex] = centerBlendWeight;
            }
            if (columnCountByCell[cellIndex] > 0U) {
                fallbackWeightsByTile[tileIndex][cellIndex] = std::max(
                    columnWeightSumByCell[cellIndex] / static_cast<double>(columnCountByCell[cellIndex]), 1.0e-6);
            }
        }
    }

    for (std::size_t cellIndex = 0U; cellIndex < flowCellCount; ++cellIndex) {
        double centerTotalWeight = 0.0;
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            centerTotalWeight += centerWeightsByTile[tileIndex][cellIndex];
        }
        const auto& activeWeightsByTile = (centerTotalWeight > 0.0) ? centerWeightsByTile : fallbackWeightsByTile;
        world::CompensatedSum totalWeightSum{};
        std::size_t lastCoveringTile = tileCount;
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const double weight = activeWeightsByTile[tileIndex][cellIndex];
            if (weight > 0.0) {
                world::accumulate(totalWeightSum, weight);
                lastCoveringTile = tileIndex;
            }
        }
        const double totalWeight = world::combined(totalWeightSum);
        if (!(totalWeight > 0.0) || lastCoveringTile >= tileCount) {
            continue;
        }
        partition.cellCoveredByAnyTile[cellIndex] = 1U;
        double allocatedSum = 0.0;
        for (std::size_t tileIndex = 0U; tileIndex < lastCoveringTile; ++tileIndex) {
            const double weight = activeWeightsByTile[tileIndex][cellIndex];
            if (weight > 0.0) {
                const double share = weight / totalWeight;
                partition.flowCellShareByTile[tileIndex][cellIndex] = share;
                allocatedSum += share;
            }
        }
        partition.flowCellShareByTile[lastCoveringTile][cellIndex] = std::max(0.0, 1.0 - allocatedSum);
    }

    partition.valid = true;
    return partition;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
