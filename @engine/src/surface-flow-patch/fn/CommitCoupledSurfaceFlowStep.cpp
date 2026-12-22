#include "surface-flow-patch/fn/CommitCoupledSurfaceFlowStep.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

void commitCoupledSurfaceFlowStepToStore(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, std::uint64_t runningCanonicalSubstep, double runningElapsedSeconds,
    const simulation::time::SimulationClock& stepClock, std::span<const std::uint8_t> tileReceivedExternalInput,
    std::span<const std::vector<simulation::surfaceFlow::SurfaceFlowLedger>> perTileSubstepLedgers,
    const std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>& stagedPhysicalApplySubsteps,
    StagedSeamFluxHistoryBatch& stagedSeamHistories,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingDeferredOuterRecords,
    core::WorkQueue* workQueue) {
    const std::size_t tileCount = coupledTiles.size();
    const auto& coupledState = store.coupledStateBuffer;
    const auto& coupledSkinTemperatures = store.coupledSkinTemperaturesBuffer;
    const bool componentHasExternalInput =
        std::ranges::any_of(coupledTiles,
                            [](const LocalSurfaceFlowPatch* tile) noexcept {
                                return tile->hasExternalPhysicalInput;
                            }) ||
        std::ranges::any_of(tileReceivedExternalInput, [](std::uint8_t received) noexcept {
            return received != 0U;
        });

    const auto commitTile = [&](std::size_t tileIndex) noexcept {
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
        tile.completedCanonicalSubsteps = runningCanonicalSubstep;
        tile.localElapsedSeconds = runningElapsedSeconds;
        tile.lastSimulationClock = stepClock;
        tile.hasExternalPhysicalInput = tile.hasExternalPhysicalInput || componentHasExternalInput;
        for (const auto& substepTileLedger : perTileSubstepLedgers[tileIndex]) {
            simulation::surfaceFlow::appendSurfaceFlowLedger(tile.cumulativeLedger, substepTileLedger);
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
    commitStagedSeamFluxHistoryBatch(store, stagedSeamHistories);
    commitDeferredOuterSeamObligations(store, pendingDeferredOuterRecords, false);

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
