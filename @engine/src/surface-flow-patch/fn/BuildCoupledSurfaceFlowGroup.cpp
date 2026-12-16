#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowGroup.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] bool containsTileKey(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                   const WorldSurfaceFlowTileKey& candidateKey) noexcept {
    return std::ranges::any_of(coupledTiles, [&](const LocalSurfaceFlowPatch* tile) noexcept {
        return tile->tileKey == candidateKey;
    });
}

void appendSeamEdges(const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile,
                     std::size_t firstTileCellOffset, std::size_t secondTileCellOffset, bool isEastWestSeam,
                     simulation::surfaceFlow::SurfaceFlowGraph& graph) {
    const std::uint32_t side = firstTile.gridSideCells;
    const double radiusMeters = firstTile.planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * firstTile.cellSpacingMeters;
    const double inverseSide = 1.0 / static_cast<double>(side);

    for (std::uint32_t seamIndex = 0U; seamIndex < side; ++seamIndex) {
        const std::uint32_t firstRow = isEastWestSeam ? seamIndex : (side - 1U);
        const std::uint32_t firstColumn = isEastWestSeam ? (side - 1U) : seamIndex;
        const std::uint32_t secondRow = isEastWestSeam ? seamIndex : 0U;
        const std::uint32_t secondColumn = isEastWestSeam ? 0U : seamIndex;

        const glm::dvec3 firstCenter =
            computeWorldSurfaceFlowTileCellDirection(firstTile.tileKey, firstRow, firstColumn, side, radiusMeters,
                                                     tileStrideMeters) *
            radiusMeters;
        const glm::dvec3 secondCenter =
            computeWorldSurfaceFlowTileCellDirection(secondTile.tileKey, secondRow, secondColumn, side, radiusMeters,
                                                     tileStrideMeters) *
            radiusMeters;

        const double startHorizontal = isEastWestSeam ? 1.0 : (static_cast<double>(seamIndex) * inverseSide);
        const double startVertical = isEastWestSeam ? (static_cast<double>(seamIndex) * inverseSide) : 1.0;
        const double endHorizontal = isEastWestSeam ? 1.0 : (static_cast<double>(seamIndex + 1U) * inverseSide);
        const double endVertical = isEastWestSeam ? (static_cast<double>(seamIndex + 1U) * inverseSide) : 1.0;

        const glm::dvec3 startCorner =
            computeWorldSurfaceFlowTileDirectionAtFractions(firstTile.tileKey, startHorizontal, startVertical,
                                                            radiusMeters, tileStrideMeters) *
            radiusMeters;
        const glm::dvec3 endCorner =
            computeWorldSurfaceFlowTileDirectionAtFractions(firstTile.tileKey, endHorizontal, endVertical, radiusMeters,
                                                            tileStrideMeters) *
            radiusMeters;

        const std::uint32_t firstCellIndex =
            static_cast<std::uint32_t>(firstTileCellOffset + static_cast<std::size_t>(firstRow) * side + firstColumn);
        const std::uint32_t secondCellIndex = static_cast<std::uint32_t>(
            secondTileCellOffset + static_cast<std::size_t>(secondRow) * side + secondColumn);

        graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
            .firstCellIndex = firstCellIndex,
            .secondCellIndex = secondCellIndex,
            .edgeLengthMeters = std::max(glm::length(endCorner - startCorner), 1.0e-6),
            .centerDistanceMeters = std::max(glm::length(secondCenter - firstCenter), 1.0e-6),
        });
    }
}

} // namespace

double computeOpenBoundaryRelaxationRate(std::uint32_t rimDistance, bool isOpenBoundaryCell) noexcept {
    if (!isOpenBoundaryCell || rimDistance >= defaultLocalFlowOpenBoundaryWidthCells) {
        return 0.0;
    }
    const double rimFraction = static_cast<double>(defaultLocalFlowOpenBoundaryWidthCells - rimDistance) /
                               static_cast<double>(defaultLocalFlowOpenBoundaryWidthCells);
    return defaultLocalFlowOpenBoundaryBaseRelaxationPerSecond * rimFraction * rimFraction;
}

std::expected<CoupledSurfaceFlowGroupLayout, std::string> assembleCoupledSurfaceFlowGroup(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles) {
    if (coupledTiles.size() < 2U) {
        return std::unexpected("Coupled surface-flow group requires at least two synchronized tiles");
    }

    const std::uint32_t side = coupledTiles.front()->gridSideCells;
    const std::size_t cellsPerTile = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const std::size_t internalEdgesPerTile = coupledTiles.front()->sharedGraph->edges.size();
    const std::size_t tileCount = coupledTiles.size();

    CoupledSurfaceFlowGroupLayout layout{
        .gridSideCells = side,
        .cellsPerTile = cellsPerTile,
        .internalEdgesPerTile = internalEdgesPerTile,
    };

    auto& graph = store.coupledGraphBuffer;
    auto& state = store.coupledStateBuffer;
    graph.cellAreasSquareMeters.clear();
    graph.edges.clear();
    state.cells.clear();
    state.edgeUnitDischargesSquareMetersPerSecond.clear();

    graph.cellAreasSquareMeters.reserve(tileCount * cellsPerTile);
    state.cells.reserve(tileCount * cellsPerTile);
    graph.edges.reserve(tileCount * internalEdgesPerTile + tileCount * static_cast<std::size_t>(side) * 2U);
    state.edgeUnitDischargesSquareMetersPerSecond.reserve(tileCount * internalEdgesPerTile +
                                                          tileCount * static_cast<std::size_t>(side) * 2U);

    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * cellsPerTile;

        WorldSurfaceFlowTileKey westKey = tile.tileKey;
        --westKey.tileHorizontalIndex;
        WorldSurfaceFlowTileKey eastKey = tile.tileKey;
        ++eastKey.tileHorizontalIndex;
        WorldSurfaceFlowTileKey northKey = tile.tileKey;
        --northKey.tileVerticalIndex;
        WorldSurfaceFlowTileKey southKey = tile.tileKey;
        ++southKey.tileVerticalIndex;

        const bool hasWest = containsTileKey(coupledTiles, westKey);
        const bool hasEast = containsTileKey(coupledTiles, eastKey);
        const bool hasNorth = containsTileKey(coupledTiles, northKey);
        const bool hasSouth = containsTileKey(coupledTiles, southKey);

        graph.cellAreasSquareMeters.insert(graph.cellAreasSquareMeters.end(),
                                           tile.sharedGraph->cellAreasSquareMeters.begin(),
                                           tile.sharedGraph->cellAreasSquareMeters.end());

        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
                auto cell = tile.state.cells[localIndex];
                const std::uint32_t westDistance = hasWest ? side : column;
                const std::uint32_t eastDistance = hasEast ? side : (side - 1U - column);
                const std::uint32_t northDistance = hasNorth ? side : row;
                const std::uint32_t southDistance = hasSouth ? side : (side - 1U - row);
                const std::uint32_t uncoupledRimDistance =
                    std::min({westDistance, eastDistance, northDistance, southDistance});
                cell.boundaryRelaxationRatePerSecond = computeOpenBoundaryRelaxationRate(
                    uncoupledRimDistance, tile.cellOpenBoundaryMask[localIndex] != 0U);
                state.cells.push_back(cell);
            }
        }

        for (const auto& edge : tile.sharedGraph->edges) {
            graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
                .firstCellIndex = static_cast<std::uint32_t>(cellOffset + edge.firstCellIndex),
                .secondCellIndex = static_cast<std::uint32_t>(cellOffset + edge.secondCellIndex),
                .edgeLengthMeters = edge.edgeLengthMeters,
                .centerDistanceMeters = edge.centerDistanceMeters,
            });
        }
        state.edgeUnitDischargesSquareMetersPerSecond.insert(state.edgeUnitDischargesSquareMetersPerSecond.end(),
                                                             tile.state.edgeUnitDischargesSquareMetersPerSecond.begin(),
                                                             tile.state.edgeUnitDischargesSquareMetersPerSecond.end());
    }

    for (std::size_t firstIndex = 0U; firstIndex < tileCount; ++firstIndex) {
        const auto& firstTile = *coupledTiles[firstIndex];
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < tileCount; ++secondIndex) {
            const auto& secondTile = *coupledTiles[secondIndex];
            if (firstTile.tileKey.cubeFaceIndex != secondTile.tileKey.cubeFaceIndex) {
                continue;
            }
            const bool isEastWestSeam =
                secondTile.tileKey.tileHorizontalIndex == firstTile.tileKey.tileHorizontalIndex + 1 &&
                secondTile.tileKey.tileVerticalIndex == firstTile.tileKey.tileVerticalIndex;
            const bool isNorthSouthSeam =
                secondTile.tileKey.tileVerticalIndex == firstTile.tileKey.tileVerticalIndex + 1 &&
                secondTile.tileKey.tileHorizontalIndex == firstTile.tileKey.tileHorizontalIndex;
            if (!isEastWestSeam && !isNorthSouthSeam) {
                continue;
            }

            const std::size_t edgeOffset = graph.edges.size();
            appendSeamEdges(firstTile, secondTile, firstIndex * cellsPerTile, secondIndex * cellsPerTile,
                            isEastWestSeam, graph);

            const WorldSurfaceFlowSeamKey seamKey{
                .firstTileKey = firstTile.tileKey,
                .secondTileKey = secondTile.tileKey,
            };
            const auto savedIterator = store.seamEdgeDischargesSquareMetersPerSecond.find(seamKey);
            if (savedIterator != store.seamEdgeDischargesSquareMetersPerSecond.end() &&
                savedIterator->second.size() == side) {
                state.edgeUnitDischargesSquareMetersPerSecond.insert(
                    state.edgeUnitDischargesSquareMetersPerSecond.end(), savedIterator->second.begin(),
                    savedIterator->second.end());
            } else {
                state.edgeUnitDischargesSquareMetersPerSecond.insert(
                    state.edgeUnitDischargesSquareMetersPerSecond.end(), side, 0.0);
            }
            layout.seamBindings.push_back(CoupledSurfaceFlowSeamBinding{
                .seamKey = seamKey,
                .edgeOffset = edgeOffset,
                .edgeCount = side,
            });
        }
    }

    if (auto adjacency = simulation::surfaceFlow::buildSurfaceFlowAdjacency(graph); !adjacency) {
        return std::unexpected(std::move(adjacency.error()));
    }
    return layout;
}

} // namespace derivean::engine::surfaceFlowPatch
