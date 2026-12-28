#pragma once

#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegionalBridge.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

// Builds continuous Delaunay-blended stratigraphic profiles directly on the 4-stride seam-aligned bridge grid with
// relative stack top 0.0 using cached full-parent-column normalization tables (zero tile-center subgrid shifts).
inline void buildContinuousBridgeHorizonProfiles(
    const simulation::planetColumns::PlanetColumns& columns, const RegionalLandscapeCache& regionalCache,
    std::span<const CoarseRegionalBridgeNode> coarseBridge, double planetRadiusMeters, std::uint64_t worldSeed,
    std::vector<mesoscaleIncision::StratifiedHorizonProfile>& outProfiles) {
    struct CachedBridgeParentColumn {
        std::uint32_t cellIndex = 0U;
        std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable> table{};
        stratigraphicSubgrid::PreparedParentColumnDisaggregationBases preparedBases{};
    };

    const std::uint64_t effectiveSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed;

    // A mesoscale bridge tile touches ~3-7 unique parent Voronoi columns: use a flat inline lookup table with vector
    // fallback instead of heap-allocating std::unordered_map buckets.
    constexpr std::size_t inlineCapacity = 16U;
    std::array<CachedBridgeParentColumn, inlineCapacity> inlineColumns{};
    std::size_t inlineCount = 0U;
    std::vector<CachedBridgeParentColumn> overflowColumns;

    const auto findColumn = [&](std::uint32_t cellIndex) noexcept -> const CachedBridgeParentColumn* {
        for (std::size_t index = 0U; index < inlineCount; ++index) {
            if (inlineColumns[index].cellIndex == cellIndex) {
                return &inlineColumns[index];
            }
        }
        for (const auto& entry : overflowColumns) {
            if (entry.cellIndex == cellIndex) {
                return &entry;
            }
        }
        return nullptr;
    };

    for (const auto& bridgeNode : coarseBridge) {
        for (const std::uint32_t cellIndex : bridgeNode.vertexCellIndices) {
            if (findColumn(cellIndex) != nullptr) {
                continue;
            }
            CachedBridgeParentColumn entry{};
            entry.cellIndex = cellIndex;
            entry.table = regionalCache.acquireColumnNormalizationScaleTable(cellIndex);
            if (entry.table) {
                entry.preparedBases = stratigraphicSubgrid::prepareParentColumnDisaggregationBases(
                    *entry.table, planetRadiusMeters, effectiveSeed);
            }
            if (inlineCount < inlineCapacity) {
                inlineColumns[inlineCount++] = std::move(entry);
            } else {
                overflowColumns.push_back(std::move(entry));
            }
        }
    }

    outProfiles.resize(coarseBridge.size());
    for (std::size_t bridgeIndex = 0U; bridgeIndex < coarseBridge.size(); ++bridgeIndex) {
        const auto& bridgeNode = coarseBridge[bridgeIndex];
        std::array<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*, 3U> vertexTables{};
        std::array<const stratigraphicSubgrid::PreparedParentColumnDisaggregationBases*, 3U> vertexBases{};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const CachedBridgeParentColumn* found = findColumn(bridgeNode.vertexCellIndices[corner]);
            if (found != nullptr && found->table) {
                vertexTables[corner] = found->table.get();
                vertexBases[corner] = &found->preparedBases;
            }
        }
        const stratigraphicSubgrid::StratigraphicSubgridCell continuousCell =
            stratigraphicSubgrid::evaluateContinuousStratigraphicSubgridCellWithBases(
                columns, vertexTables, vertexBases, bridgeNode.vertexCellIndices, bridgeNode.barycentricWeights,
                bridgeNode.worldUnitDirection, bridgeNode.continuousRegime.crustMaterialOriginDirection,
                bridgeNode.macroElevationMeters, planetRadiusMeters, worldSeed);
        outProfiles[bridgeIndex] =
            stratigraphicSubgrid::convertSubgridCellToHorizonProfile(continuousCell, 0.0, 0.0, 0.0);
    }
}

} // namespace derivean::engine::regionalLandscape::detail
