// Cohesive coupled multi-tile surface-flow domain builder (~253 lines): assembles canonical 3 x 3 domain graphs,
// inter-tile seam bindings, and resident coupled cell/skin/crust state buffers.
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] bool cachedLayoutMatchesTiles(const CoupledSurfaceFlowDomainLayout& layout,
                                            const simulation::surfaceFlow::SurfaceFlowGraph& graph,
                                            std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                            std::uint32_t side) noexcept {
    if (layout.gridSideCells != side || layout.tileKeys.size() != coupledTiles.size() ||
        layout.tileImpermeableBorderMasks.size() != coupledTiles.size() ||
        graph.cellAreasSquareMeters.size() != coupledTiles.size() * layout.cellsPerTile) {
        return false;
    }
    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        if (layout.tileKeys[tileIndex] != coupledTiles[tileIndex]->tileKey ||
            layout.tileImpermeableBorderMasks[tileIndex] != coupledTiles[tileIndex]->impermeableBorderMask) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool canReuseResidentCoupledStateBuffer(const PersistentSurfaceFlowStore& store,
                                                      std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                                      std::size_t cellsPerTile) noexcept {
    const std::size_t tileCount = coupledTiles.size();
    if (!store.coupledStateBufferResident || store.residentCoupledTilePointers.size() != tileCount ||
        store.residentCoupledTileDigests.size() != tileCount || store.residentCoupledTileSubsteps.size() != tileCount ||
        store.residentCoupledTileElapsedSeconds.size() != tileCount ||
        store.coupledStateBuffer.cells.size() != tileCount * cellsPerTile ||
        store.coupledStateBuffer.edgeUnitDischargesSquareMetersPerSecond.size() !=
            store.cachedCoupledDomainGraph.edges.size() ||
        store.coupledSkinTemperaturesBuffer.size() != tileCount * cellsPerTile ||
        store.coupledCrustThicknessesBuffer.size() != tileCount * cellsPerTile) {
        return false;
    }
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const LocalSurfaceFlowPatch* tile = coupledTiles[tileIndex];
        if (store.residentCoupledTilePointers[tileIndex] != tile || tile->lastCommittedStateDigest == 0U ||
            store.residentCoupledTileDigests[tileIndex] != tile->lastCommittedStateDigest ||
            store.residentCoupledTileSubsteps[tileIndex] != tile->completedCanonicalSubsteps ||
            store.residentCoupledTileElapsedSeconds[tileIndex] != tile->localElapsedSeconds) {
            return false;
        }
    }
    return true;
}

} // namespace

std::expected<void, std::string> assembleCoupledSurfaceFlowDomain(PersistentSurfaceFlowStore& store,
                                                                  std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                                                  const simulation::time::SimulationClock& initialClock,
                                                                  core::WorkQueue* workQueue) {
    if (coupledTiles.empty()) {
        return std::unexpected("Coupled surface-flow domain requires at least one active tile");
    }
    const std::uint32_t side = coupledTiles.front()->gridSideCells;
    if (side < 2U) {
        return std::unexpected("Coupled surface-flow domain requires gridSideCells >= 2");
    }
    const std::size_t cellsPerTile = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const std::size_t internalEdgesPerTile = 2U * static_cast<std::size_t>(side) * static_cast<std::size_t>(side - 1U);
    for (const LocalSurfaceFlowPatch* tile : coupledTiles) {
        if (tile == nullptr || !tile->sharedGraph || tile->gridSideCells != side ||
            tile->state.cells.size() != cellsPerTile ||
            tile->state.edgeUnitDischargesSquareMetersPerSecond.size() != internalEdgesPerTile) {
            return std::unexpected("Coupled surface-flow domain tile has mismatched geometry or state dimensions");
        }
    }

    auto& layout = store.cachedCoupledDomainLayout;
    auto& graph = store.cachedCoupledDomainGraph;
    const bool layoutReused = cachedLayoutMatchesTiles(layout, graph, coupledTiles, side);
    if (!layoutReused) {
        store.coupledStateBufferResident = false;
        const std::size_t tileCount = coupledTiles.size();
        const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
        const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;

        layout = {};
        layout.gridSideCells = side;
        layout.cellsPerTile = cellsPerTile;
        layout.internalEdgesPerTile = internalEdgesPerTile;
        layout.tileKeys.reserve(tileCount);
        layout.tileImpermeableBorderMasks.reserve(tileCount);
        layout.tileCoupledBorderMasks.assign(tileCount, 0U);

        graph = {};
        graph.cellAreasSquareMeters.reserve(tileCount * cellsPerTile);
        graph.edges.reserve(tileCount * internalEdgesPerTile + 4U * tileCount * side);

        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const auto& tile = *coupledTiles[tileIndex];
            const std::size_t cellOffset = tileIndex * cellsPerTile;
            layout.tileKeys.push_back(tile.tileKey);
            layout.tileImpermeableBorderMasks.push_back(tile.impermeableBorderMask);
            graph.cellAreasSquareMeters.insert(graph.cellAreasSquareMeters.end(),
                                               tile.sharedGraph->cellAreasSquareMeters.begin(),
                                               tile.sharedGraph->cellAreasSquareMeters.end());
            for (const auto& edge : tile.sharedGraph->edges) {
                graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
                    .firstCellIndex = static_cast<std::uint32_t>(cellOffset + edge.firstCellIndex),
                    .secondCellIndex = static_cast<std::uint32_t>(cellOffset + edge.secondCellIndex),
                    .edgeLengthMeters = edge.edgeLengthMeters,
                    .centerDistanceMeters = edge.centerDistanceMeters,
                });
            }
        }

        for (std::size_t firstIndex = 0U; firstIndex < tileCount; ++firstIndex) {
            for (std::size_t secondIndex = firstIndex + 1U; secondIndex < tileCount; ++secondIndex) {
                const auto descriptor =
                    resolveSharedTileSeamDescriptor(coupledTiles[firstIndex]->tileKey,
                                                    coupledTiles[secondIndex]->tileKey, radiusMeters, tileStrideMeters);
                if (!descriptor) {
                    continue;
                }
                const std::uint8_t firstBorderBit = tileBorderMaskBit(descriptor->firstTileBorderSide);
                const std::uint8_t secondBorderBit = tileBorderMaskBit(descriptor->secondTileBorderSide);
                if ((coupledTiles[firstIndex]->impermeableBorderMask & firstBorderBit) != 0U ||
                    (coupledTiles[secondIndex]->impermeableBorderMask & secondBorderBit) != 0U) {
                    continue;
                }
                layout.tileCoupledBorderMasks[firstIndex] |= firstBorderBit;
                layout.tileCoupledBorderMasks[secondIndex] |= secondBorderBit;
                const std::size_t edgeOffset = graph.edges.size();
                appendCoupledSeamEdges(*coupledTiles[firstIndex], *coupledTiles[secondIndex], firstIndex * cellsPerTile,
                                       secondIndex * cellsPerTile, *descriptor, graph);
                layout.seamBindings.push_back(CoupledSurfaceFlowSeamBinding{
                    .descriptor = *descriptor,
                    .firstTileIndex = firstIndex,
                    .secondTileIndex = secondIndex,
                    .edgeOffset = edgeOffset,
                    .edgeCount = side,
                });
            }
        }

        layout.cellOpenSidesMasks.assign(tileCount * cellsPerTile, 0U);
        layout.cellOpenFaceLengthsMeters.assign(tileCount * cellsPerTile, 0.0);
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const auto& tile = *coupledTiles[tileIndex];
            const std::uint8_t blockedSides =
                static_cast<std::uint8_t>(layout.tileCoupledBorderMasks[tileIndex] | tile.impermeableBorderMask);
            const std::uint8_t allowedSides =
                static_cast<std::uint8_t>(0x0FU & ~static_cast<unsigned int>(blockedSides));
            const std::size_t cellOffset = tileIndex * cellsPerTile;
            for (std::uint32_t row = 0U; row < side; ++row) {
                for (std::uint32_t column = 0U; column < side; ++column) {
                    const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
                    if (tile.cellOpenBoundaryMask[localIndex] == 0U || allowedSides == 0U) {
                        continue;
                    }
                    const double openLength =
                        computeTileRimOpenFaceLengthMeters(*tile.sharedGraph, row, column, side, allowedSides);
                    if (openLength > 0.0) {
                        layout.cellOpenSidesMasks[cellOffset + localIndex] = allowedSides;
                        layout.cellOpenFaceLengthsMeters[cellOffset + localIndex] = openLength;
                    }
                }
            }
        }

        if (auto adjacency = simulation::surfaceFlow::buildSurfaceFlowAdjacency(graph); !adjacency) {
            layout = {};
            graph = {};
            return std::unexpected(std::move(adjacency.error()));
        }
    }

    if (layoutReused && canReuseResidentCoupledStateBuffer(store, coupledTiles, cellsPerTile)) {
        return {};
    }

    auto& state = store.coupledStateBuffer;
    auto& skinTemperatures = store.coupledSkinTemperaturesBuffer;
    auto& crustThicknesses = store.coupledCrustThicknessesBuffer;
    const std::size_t tileCount = coupledTiles.size();
    state.cells.resize(tileCount * cellsPerTile);
    state.edgeUnitDischargesSquareMetersPerSecond.resize(graph.edges.size());
    skinTemperatures.resize(tileCount * cellsPerTile);
    crustThicknesses.resize(tileCount * cellsPerTile);

    const auto packTile = [&](std::size_t tileIndex) noexcept {
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * cellsPerTile;
        const std::size_t edgeOffset = tileIndex * internalEdgesPerTile;
        std::copy_n(tile.state.cells.begin(), cellsPerTile,
                    state.cells.begin() + static_cast<std::ptrdiff_t>(cellOffset));
        std::copy_n(tile.state.edgeUnitDischargesSquareMetersPerSecond.begin(), internalEdgesPerTile,
                    state.edgeUnitDischargesSquareMetersPerSecond.begin() + static_cast<std::ptrdiff_t>(edgeOffset));
        if (tile.cellSkinTemperaturesKelvin.size() == cellsPerTile) {
            std::copy_n(tile.cellSkinTemperaturesKelvin.begin(), cellsPerTile,
                        skinTemperatures.begin() + static_cast<std::ptrdiff_t>(cellOffset));
        } else {
            for (std::size_t localIndex = 0U; localIndex < cellsPerTile; ++localIndex) {
                skinTemperatures[cellOffset + localIndex] = tile.state.cells[localIndex].temperatureKelvin;
            }
        }
        if (tile.cellCrustThicknessMeters.size() == cellsPerTile) {
            std::copy_n(tile.cellCrustThicknessMeters.begin(), cellsPerTile,
                        crustThicknesses.begin() + static_cast<std::ptrdiff_t>(cellOffset));
        } else {
            std::fill_n(crustThicknesses.begin() + static_cast<std::ptrdiff_t>(cellOffset), cellsPerTile,
                        defaultRadiativeConductiveBoundaryLayerMeters);
        }
    };
    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            packTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, packTile);
    }

    const LocalAstronomicalTidalForcing initialForcing =
        evaluateLocalAstronomicalTidalForcing(*coupledTiles.front(), initialClock);
    std::vector<double> initializedSeamDischarges;
    for (const auto& binding : layout.seamBindings) {
        const auto savedIterator = store.seamEdgeDischargesSquareMetersPerSecond.find(binding.descriptor.seamKey);
        if (savedIterator != store.seamEdgeDischargesSquareMetersPerSecond.end() &&
            savedIterator->second.size() == binding.edgeCount) {
            std::copy_n(savedIterator->second.begin(), binding.edgeCount,
                        state.edgeUnitDischargesSquareMetersPerSecond.begin() +
                            static_cast<std::ptrdiff_t>(binding.edgeOffset));
        } else {
            initializeCoupledSeamDischarges(*coupledTiles[binding.firstTileIndex],
                                            *coupledTiles[binding.secondTileIndex], binding.descriptor, initialForcing,
                                            initializedSeamDischarges);
            std::copy_n(initializedSeamDischarges.begin(), binding.edgeCount,
                        state.edgeUnitDischargesSquareMetersPerSecond.begin() +
                            static_cast<std::ptrdiff_t>(binding.edgeOffset));
        }
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
