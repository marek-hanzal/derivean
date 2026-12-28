#pragma once

#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/fn/InternalMesoscaleRegionalBridge.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

// Builds continuous Delaunay-blended stratigraphic profiles directly on the 4-stride seam-aligned bridge grid with
// relative stack top 0.0 using cached full-parent-column normalization tables (zero tile-center subgrid shifts).
inline void buildContinuousBridgeHorizonProfiles(
    const simulation::planetColumns::PlanetColumns& columns, const RegionalLandscapeCache& regionalCache,
    std::span<const CoarseRegionalBridgeNode> coarseBridge, double planetRadiusMeters, std::uint64_t worldSeed,
    std::vector<mesoscaleIncision::StratifiedHorizonProfile>& outProfiles) {
    std::unordered_map<std::uint32_t, std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable>>
        columnTables;
    for (const auto& bridgeNode : coarseBridge) {
        for (const std::uint32_t cellIndex : bridgeNode.vertexCellIndices) {
            if (columnTables.find(cellIndex) == columnTables.end()) {
                columnTables.emplace(cellIndex, regionalCache.acquireColumnNormalizationScaleTable(cellIndex));
            }
        }
    }
    outProfiles.resize(coarseBridge.size());
    for (std::size_t bridgeIndex = 0U; bridgeIndex < coarseBridge.size(); ++bridgeIndex) {
        const auto& bridgeNode = coarseBridge[bridgeIndex];
        std::array<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*, 3U> vertexTables{};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const auto iterator = columnTables.find(bridgeNode.vertexCellIndices[corner]);
            vertexTables[corner] = iterator != columnTables.end() ? iterator->second.get() : nullptr;
        }
        const stratigraphicSubgrid::StratigraphicSubgridCell continuousCell =
            stratigraphicSubgrid::evaluateContinuousStratigraphicSubgridCell(
                columns, vertexTables, bridgeNode.vertexCellIndices, bridgeNode.barycentricWeights,
                bridgeNode.worldUnitDirection, bridgeNode.continuousRegime.crustMaterialOriginDirection,
                bridgeNode.macroElevationMeters, planetRadiusMeters, worldSeed);
        outProfiles[bridgeIndex] =
            stratigraphicSubgrid::convertSubgridCellToHorizonProfile(continuousCell, 0.0, 0.0, 0.0);
    }
}

} // namespace derivean::engine::regionalLandscape::detail
