#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

// Four canonical 0.05 s substeps per cancellation check (~3-5 ms wall time), keeping catch-up both rapidly
// cancellable and strictly bitwise identical to synchronous multi-batch catch-up and live stepping.
constexpr std::uint64_t cancellableCatchUpBatchSubsteps = 4U;

} // namespace

std::expected<LocalSurfaceFlowPatch, std::string> buildAndCatchUpSurfaceFlowTilePrivately(
    const planetRun::Snapshot& planetSnapshot, const WorldSurfaceFlowTileKey& tileKey,
    std::optional<ArchivedSurfaceFlowTileState> archivedState, double targetSessionElapsedSeconds,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow tile catch-up cancelled");
    }
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return std::unexpected("Cannot prepare local surface-flow tile without a valid planet snapshot");
    }

    const double radiusMeters = planetSnapshot.sample->matter->reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);

    LocalSurfaceFlowPatch patch{};
    patch.tileKey = tileKey;
    if (archivedState) {
        if (!restoreArchivedSurfaceFlowTile(patch, *archivedState, planetSnapshot, workQueue)) {
            return std::unexpected("Failed to restore archived local surface-flow tile state");
        }
    } else {
        const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters);
        initializeLocalSurfaceFlowPatch(patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false);
        patch.localElapsedSeconds = 0.0;
        patch.completedCanonicalSubsteps = 0U;
    }

    if (!patch.hasActiveMobileFlow) {
        patch.completedCanonicalSubsteps = targetSubsteps;
        patch.localElapsedSeconds = safeTargetSeconds;
        patch.lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, safeTargetSeconds);
        return patch;
    }

    simulation::surfaceFlow::SurfaceFlowWorkspace privateWorkspace{};
    simulation::surfaceFlow::SurfaceFlowState privateRollbackState{};
    while (patch.completedCanonicalSubsteps < targetSubsteps) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow tile catch-up cancelled");
        }
        const std::uint64_t remainingSubsteps = targetSubsteps - patch.completedCanonicalSubsteps;
        const std::uint64_t batchSubsteps = std::min(remainingSubsteps, cancellableCatchUpBatchSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        const std::uint64_t previousSubsteps = patch.completedCanonicalSubsteps;
        auto stepped = stepLocalSurfaceFlowPatch(patch, patch.lastSimulationClock, batchSeconds, &privateWorkspace,
                                                 workQueue, &privateRollbackState, 0U, false);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(patch.completedCanonicalSubsteps > previousSubsteps)) {
            break;
        }
    }
    return patch;
}

std::expected<LocalSurfaceFlowPatch*, std::string> commitPreparedPersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch preparedTile, core::WorkQueue* workQueue) {
    const WorldSurfaceFlowTileKey tileKey = preparedTile.tileKey;
    if (store.sourceRunIdentity != tileKey.sourceRunIdentity ||
        store.sourceMatterRevision != tileKey.sourceMatterRevision) {
        return std::unexpected("Prepared surface-flow tile belongs to a stale planet session");
    }

    if (store.activeTileKey && *store.activeTileKey != tileKey) {
        if (const auto previousIterator = store.tiles.find(*store.activeTileKey);
            previousIterator != store.tiles.end()) {
            previousIterator->second.patch.snapshot.reset();
        }
    }

    store.archivedTiles.erase(tileKey);
    auto [tileIterator, inserted] = store.tiles.insert_or_assign(tileKey, PersistentSurfaceFlowTileEntry{});
    auto& entry = tileIterator->second;
    entry.patch = std::move(preparedTile);
    entry.lastAccessSequence = ++store.nextAccessSequence;
    store.activeTileKey = tileKey;

    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    if (entry.patch.hasActiveMobileFlow) {
        if (targetSubsteps > entry.patch.completedCanonicalSubsteps) {
            const std::uint64_t residualSubsteps = targetSubsteps - entry.patch.completedCanonicalSubsteps;
            const double residualSeconds =
                static_cast<double>(residualSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
            auto stepped =
                stepLocalSurfaceFlowPatch(entry.patch, entry.patch.lastSimulationClock, residualSeconds,
                                          &store.sharedWorkspace, workQueue, &store.sharedRollbackState, 0U, false);
            if (!stepped) {
                return std::unexpected(std::move(stepped.error()));
            }
        }
        store.completedCanonicalSubsteps = entry.patch.completedCanonicalSubsteps;
        static_cast<void>(
            publishPersistentSurfaceFlowNeighborhoodSnapshot(store, entry.patch, ++store.nextPatchRevision));
    } else {
        store.completedCanonicalSubsteps = targetSubsteps;
    }

    if (inserted) {
        const bool isActive = entry.patch.hasActiveMobileFlow;
        const std::size_t limit = isActive ? std::max<std::size_t>(1U, store.maximumCachedActiveTiles)
                                           : std::max<std::size_t>(1U, store.maximumCachedInactiveTiles);
        evictAndArchiveOldestTilesAboveLimit(store, isActive, limit, tileKey);
    }
    return &entry.patch;
}

} // namespace derivean::engine::surfaceFlowPatch
