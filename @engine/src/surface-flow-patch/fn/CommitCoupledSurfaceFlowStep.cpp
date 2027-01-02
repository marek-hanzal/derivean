#include "surface-flow-patch/fn/CommitCoupledSurfaceFlowStep.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

void packCoupledSurfaceFlowStateFromTiles(PersistentSurfaceFlowStore& store,
                                          std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                          const CoupledSurfaceFlowDomainLayout& layout, core::WorkQueue* workQueue) {
    auto& state = store.coupledStateBuffer;
    auto& skinTemperatures = store.coupledSkinTemperaturesBuffer;
    auto& breakingFoam = store.coupledBreakingFoamBuffer;
    const std::size_t tileCount = coupledTiles.size();
    const bool isWaterDomain = coupledTiles.front()->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
    state.cells.resize(tileCount * layout.cellsPerTile);
    state.edgeUnitDischargesSquareMetersPerSecond.resize(store.cachedCoupledDomainGraph.edges.size());
    skinTemperatures.resize(tileCount * layout.cellsPerTile);
    if (isWaterDomain) {
        breakingFoam.assign(tileCount * layout.cellsPerTile, 0.0f);
    } else {
        breakingFoam.clear();
    }

    const auto packTile = [&](std::size_t tileIndex) noexcept {
        const auto& tile = *coupledTiles[tileIndex];
        const auto cellOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.cellsPerTile);
        const auto edgeOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.internalEdgesPerTile);
        std::copy_n(tile.state.cells.begin(), layout.cellsPerTile, state.cells.begin() + cellOffset);
        std::copy_n(tile.state.edgeUnitDischargesSquareMetersPerSecond.begin(), layout.internalEdgesPerTile,
                    state.edgeUnitDischargesSquareMetersPerSecond.begin() + edgeOffset);
        if (tile.cellSkinTemperaturesKelvin.size() == layout.cellsPerTile) {
            std::copy_n(tile.cellSkinTemperaturesKelvin.begin(), layout.cellsPerTile,
                        skinTemperatures.begin() + cellOffset);
        } else {
            for (std::size_t localIndex = 0U; localIndex < layout.cellsPerTile; ++localIndex) {
                skinTemperatures[static_cast<std::size_t>(cellOffset) + localIndex] =
                    tile.state.cells[localIndex].temperatureKelvin;
            }
        }
        if (isWaterDomain && tile.cellBreakingFoamFraction.size() == layout.cellsPerTile) {
            std::copy_n(tile.cellBreakingFoamFraction.begin(), layout.cellsPerTile, breakingFoam.begin() + cellOffset);
        }
    };
    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            packTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, packTile);
    }
}

void commitCoupledSurfaceFlowStepToStore(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, std::uint64_t runningCanonicalSubstep, double runningElapsedSeconds,
    const simulation::time::SimulationClock& stepClock, std::span<const std::uint8_t> tileReceivedExternalInput,
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> perTileSubstepLedgersFlat, std::size_t substepCount,
    const std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>& stagedPhysicalApplySubsteps,
    const ArenaStagedSeamFluxBatch& coupledSeamBatch, const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch,
    core::WorkQueue* workQueue) {
    const std::size_t tileCount = coupledTiles.size();
    const auto& coupledState = store.coupledStateBuffer;
    const auto& coupledSkinTemperatures = store.coupledSkinTemperaturesBuffer;
    const auto& coupledBreakingFoam = store.coupledBreakingFoamBuffer;
    const bool hasCoupledBreakingFoam = coupledBreakingFoam.size() == tileCount * layout.cellsPerTile;
    const bool componentHasExternalInput =
        std::ranges::any_of(coupledTiles,
                            [](const LocalSurfaceFlowPatch* tile) noexcept {
                                return tile->hasExternalPhysicalInput;
                            }) ||
        std::ranges::any_of(tileReceivedExternalInput, [](std::uint8_t received) noexcept {
            return received != 0U;
        });

    const auto commitTile = [&](std::size_t tileIndex) {
        auto& tile = *coupledTiles[tileIndex];
        const auto cellOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.cellsPerTile);
        const auto edgeOffset = static_cast<std::ptrdiff_t>(tileIndex * layout.internalEdgesPerTile);
        std::copy_n(coupledState.cells.begin() + cellOffset, layout.cellsPerTile, tile.state.cells.begin());
        std::copy_n(coupledState.edgeUnitDischargesSquareMetersPerSecond.begin() + edgeOffset,
                    layout.internalEdgesPerTile, tile.state.edgeUnitDischargesSquareMetersPerSecond.begin());
        if (tile.cellSkinTemperaturesKelvin.size() == layout.cellsPerTile) {
            std::copy_n(coupledSkinTemperatures.begin() + cellOffset, layout.cellsPerTile,
                        tile.cellSkinTemperaturesKelvin.begin());
        } else {
            tile.cellSkinTemperaturesKelvin.assign(coupledSkinTemperatures.begin() + cellOffset,
                                                   coupledSkinTemperatures.begin() + cellOffset +
                                                       static_cast<std::ptrdiff_t>(layout.cellsPerTile));
        }
        if (hasCoupledBreakingFoam && tile.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            tile.cellBreakingFoamFraction.assign(coupledBreakingFoam.begin() + cellOffset,
                                                 coupledBreakingFoam.begin() + cellOffset +
                                                     static_cast<std::ptrdiff_t>(layout.cellsPerTile));
        }
        tile.completedCanonicalSubsteps = runningCanonicalSubstep;
        tile.localElapsedSeconds = runningElapsedSeconds;
        tile.lastSimulationClock = stepClock;
        tile.hasExternalPhysicalInput = tile.hasExternalPhysicalInput || componentHasExternalInput;
        const std::size_t tileLedgerOffset = tileIndex * substepCount;
        for (std::size_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
            simulation::surfaceFlow::appendSurfaceFlowLedger(
                tile.cumulativeLedger, perTileSubstepLedgersFlat[tileLedgerOffset + substepIndex]);
        }
        markCommittedTileStateDigest(tile);
    };

    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            commitTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, commitTile);
    }

    for (const LocalSurfaceFlowPatch* tile : coupledTiles) {
        store.tileLastKnownCompletedSubsteps[tile->tileKey] = tile->completedCanonicalSubsteps;
    }
    for (const auto& [applicationKey, appliedSubstep] : stagedPhysicalApplySubsteps) {
        auto& existing = store.seamLastPhysicallyAppliedSubsteps[applicationKey];
        existing = std::max(existing, appliedSubstep);
    }
    commitCoupledSeamEdgeDischarges(store, layout);
    commitArenaStagedSeamFluxBatches(store, coupledSeamBatch, deferredOuterSeamBatch);
    commitDeferredOuterSeamObligationsFromBatch(store, deferredOuterSeamBatch, false);

    store.residentCoupledTilePointers.resize(tileCount);
    store.residentCoupledTileDigests.resize(tileCount);
    store.residentCoupledTileSubsteps.resize(tileCount);
    store.residentCoupledTileElapsedSeconds.resize(tileCount);
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto* tile = coupledTiles[tileIndex];
        store.residentCoupledTilePointers[tileIndex] = tile;
        store.residentCoupledTileDigests[tileIndex] = tile->lastCommittedStateDigest;
        store.residentCoupledTileSubsteps[tileIndex] = tile->completedCanonicalSubsteps;
        store.residentCoupledTileElapsedSeconds[tileIndex] = tile->localElapsedSeconds;
    }
    store.coupledStateBufferResident = true;
}

} // namespace derivean::engine::surfaceFlowPatch
