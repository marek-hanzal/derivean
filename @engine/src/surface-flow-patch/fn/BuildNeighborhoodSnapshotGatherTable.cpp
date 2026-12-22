#include "surface-flow-patch/fn/BuildNeighborhoodSnapshotGatherTable.hpp"

#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint16_t findOrInsertOwnerSlot(std::vector<WorldSurfaceFlowTileKey>& ownerKeys,
                                                  const WorldSurfaceFlowTileKey& key) {
    for (std::size_t index = 0U; index < ownerKeys.size(); ++index) {
        if (ownerKeys[index] == key) {
            return static_cast<std::uint16_t>(index);
        }
    }
    ownerKeys.push_back(key);
    return static_cast<std::uint16_t>(ownerKeys.size() - 1U);
}

} // namespace

void ensureNeighborhoodSnapshotGatherTable(LocalSurfaceFlowPatch& activePatch, std::uint32_t snapshotSide,
                                           double halfExtentMeters) {
    auto& table = activePatch.neighborhoodGatherTable;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);
    if (table.activeTileKey == activePatch.tileKey && table.snapshotSideCells == snapshotSide &&
        table.tileGridSideCells == activePatch.gridSideCells &&
        table.cellSpacingMeters == activePatch.cellSpacingMeters &&
        table.planetRadiusMeters == activePatch.planetRadiusMeters && table.cells.size() == cellCount &&
        !table.ownerTileKeys.empty()) {
        return;
    }

    table.activeTileKey = activePatch.tileKey;
    table.snapshotSideCells = snapshotSide;
    table.tileGridSideCells = activePatch.gridSideCells;
    table.cellSpacingMeters = activePatch.cellSpacingMeters;
    table.planetRadiusMeters = activePatch.planetRadiusMeters;
    table.ownerTileKeys.clear();
    table.ownerTileKeys.reserve(16U);
    table.ownerTileKeys.push_back(activePatch.tileKey);
    table.cells.resize(cellCount);

    const std::uint32_t tileSide = activePatch.gridSideCells;
    const double tileSideDouble = static_cast<double>(tileSide);
    const double spacing = activePatch.cellSpacingMeters;
    const double radiusMeters = activePatch.planetRadiusMeters;
    const std::size_t stride = tileSide;

    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtentMeters;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtentMeters;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(activePatch.centerDirectionUnit + activePatch.eastAxisUnit * (localEast / radiusMeters) +
                               activePatch.southAxisUnit * (localSouth / radiusMeters));
            const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
                activePatch.sourceRunIdentity, activePatch.sourceMatterRevision, direction, radiusMeters);
            const std::uint16_t slotIndex = findOrInsertOwnerSlot(table.ownerTileKeys, ownerKey);

            double horizontalFraction = 0.0;
            double verticalFraction = 0.0;
            NeighborhoodSnapshotGatherCell entry{};
            entry.ownerSlotIndex = slotIndex;
            if (projectDirectionOntoWorldSurfaceFlowTile(ownerKey, direction, radiusMeters, horizontalFraction,
                                                         verticalFraction)) {
                const double continuousColumn =
                    std::clamp(horizontalFraction * tileSideDouble - 0.5, 0.0, tileSideDouble - 1.0);
                const double continuousRow =
                    std::clamp(verticalFraction * tileSideDouble - 0.5, 0.0, tileSideDouble - 1.0);
                const std::size_t firstColumn = static_cast<std::size_t>(continuousColumn);
                const std::size_t firstRow = static_cast<std::size_t>(continuousRow);
                const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(tileSide - 1U));
                const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(tileSide - 1U));
                entry.northWestCellIndex = static_cast<std::uint16_t>(firstRow * stride + firstColumn);
                entry.northEastCellIndex = static_cast<std::uint16_t>(firstRow * stride + secondColumn);
                entry.southWestCellIndex = static_cast<std::uint16_t>(secondRow * stride + firstColumn);
                entry.southEastCellIndex = static_cast<std::uint16_t>(secondRow * stride + secondColumn);
                entry.weightEast = continuousColumn - static_cast<double>(firstColumn);
                entry.weightSouth = continuousRow - static_cast<double>(firstRow);
                entry.singleTap = (entry.weightEast == 0.0 && entry.weightSouth == 0.0) ? 1U : 0U;
                entry.validOwnerProjection = 1U;
            }
            table.cells[index] = entry;
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
