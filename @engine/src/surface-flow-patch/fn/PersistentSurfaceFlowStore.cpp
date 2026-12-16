#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void releaseDormantSnapshotIfDifferent(PersistentSurfaceFlowStore& store,
                                       const WorldSurfaceFlowTileKey& nextKey) noexcept {
    if (!store.activeTileKey || *store.activeTileKey == nextKey) {
        return;
    }
    if (const auto previousIterator = store.tiles.find(*store.activeTileKey); previousIterator != store.tiles.end()) {
        previousIterator->second.patch.snapshot.reset();
    }
}

[[nodiscard]] std::uint64_t computeCatchUpBatchSubstepBudget(const PersistentSurfaceFlowStore& store) noexcept {
    const double configuredBatch = (std::isfinite(store.maximumCatchUpSeconds) && store.maximumCatchUpSeconds > 1.0e-9)
                                       ? store.maximumCatchUpSeconds
                                       : defaultLocalFlowMaximumCatchUpSeconds;
    const double wholeSubsteps = std::max(1.0, std::floor(configuredBatch / defaultLocalFlowMaximumSubstepSeconds));
    return static_cast<std::uint64_t>(wholeSubsteps);
}

[[nodiscard]] std::expected<void, std::string> catchUpPatchToSessionTime(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& baseClock,
    double targetSessionSeconds, std::uint64_t targetSubsteps, core::WorkQueue* workQueue) {
    if (!patch.hasActiveMobileFlow) {
        patch.completedCanonicalSubsteps = targetSubsteps;
        patch.localElapsedSeconds = targetSessionSeconds;
        patch.lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, targetSessionSeconds);
        return {};
    }

    const std::uint64_t batchBudgetSubsteps = computeCatchUpBatchSubstepBudget(store);
    while (patch.completedCanonicalSubsteps < targetSubsteps) {
        const std::uint64_t remainingSubsteps = targetSubsteps - patch.completedCanonicalSubsteps;
        const std::uint64_t batchSubsteps = std::min(remainingSubsteps, batchBudgetSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        const std::uint64_t previousSubsteps = patch.completedCanonicalSubsteps;
        auto stepped = stepLocalSurfaceFlowPatch(patch, patch.lastSimulationClock, batchSeconds, &store.sharedWorkspace,
                                                 workQueue, &store.sharedRollbackState, 0U, false);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(patch.completedCanonicalSubsteps > previousSubsteps)) {
            break;
        }
    }
    return {};
}

} // namespace

void clearPersistentSurfaceFlowStore(PersistentSurfaceFlowStore& store) noexcept {
    store.sourceRunIdentity = 0U;
    store.sourceMatterRevision = 0U;
    store.sessionElapsedSeconds = 0.0;
    store.completedCanonicalSubsteps = 0U;
    store.activeTileKey.reset();
    store.tiles.clear();
    store.archivedTiles.clear();
    store.seamEdgeDischargesSquareMetersPerSecond.clear();
}

bool synchronizePersistentSurfaceFlowStoreSession(PersistentSurfaceFlowStore& store, std::uint64_t sourceRunIdentity,
                                                  std::uint64_t sourceMatterRevision) noexcept {
    if (store.sourceRunIdentity == sourceRunIdentity && store.sourceMatterRevision == sourceMatterRevision) {
        return false;
    }
    store.tiles.clear();
    store.archivedTiles.clear();
    store.seamEdgeDischargesSquareMetersPerSecond.clear();
    store.activeTileKey.reset();
    store.sourceRunIdentity = sourceRunIdentity;
    store.sourceMatterRevision = sourceMatterRevision;
    store.sessionElapsedSeconds = 0.0;
    store.completedCanonicalSubsteps = 0U;
    return true;
}

bool shouldSwitchPersistentSurfaceFlowTile(const PersistentSurfaceFlowStore& store, glm::dvec3 currentDirectionUnit,
                                           double planetRadiusMeters, bool /*forceCanonicalSelection*/) noexcept {
    const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || !(planetRadiusMeters > 0.0)) {
        return true;
    }
    const double directionLength = glm::length(currentDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return false;
    }
    const glm::dvec3 normalized = currentDirectionUnit / directionLength;
    const WorldSurfaceFlowTileKey canonicalKey = quantizeWorldSurfaceFlowTileKey(
        store.sourceRunIdentity, store.sourceMatterRevision, normalized, planetRadiusMeters);
    return !store.activeTileKey || *store.activeTileKey != canonicalKey;
}

std::expected<LocalSurfaceFlowPatch*, std::string> selectOrAcquirePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot, glm::dvec3 targetDirectionUnit,
    double currentSessionElapsedSeconds, bool /*forceCanonicalSelection*/, core::WorkQueue* workQueue) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return std::unexpected("Cannot select local surface-flow tile without a valid planet snapshot");
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const std::uint64_t matterRevision = matter.fields->revision;
    const double radiusMeters = matter.reference.meanSurfaceRadiusMeters;
    const bool sessionReset =
        synchronizePersistentSurfaceFlowStoreSession(store, planetSnapshot.runIdentity, matterRevision);
    const double effectiveSessionSeconds =
        sessionReset ? 0.0
                     : std::max(0.0, std::isfinite(currentSessionElapsedSeconds) ? currentSessionElapsedSeconds : 0.0);
    store.sessionElapsedSeconds = effectiveSessionSeconds;
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(effectiveSessionSeconds);
    store.completedCanonicalSubsteps = targetSubsteps;

    const double directionLength = glm::length(targetDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return std::unexpected("Target direction for local surface-flow tile must be finite and nonzero");
    }
    const glm::dvec3 normalizedTarget = targetDirectionUnit / directionLength;

    // Zero switch hysteresis: every world coordinate resolves deterministically to its single canonical owner.
    const WorldSurfaceFlowTileKey selectedKey =
        quantizeWorldSurfaceFlowTileKey(planetSnapshot.runIdentity, matterRevision, normalizedTarget, radiusMeters);
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    releaseDormantSnapshotIfDifferent(store, selectedKey);

    auto tileIterator = store.tiles.find(selectedKey);
    bool newlyInserted = false;
    if (tileIterator == store.tiles.end()) {
        PersistentSurfaceFlowTileEntry newEntry{};
        newEntry.patch.tileKey = selectedKey;
        if (const auto archivedIterator = store.archivedTiles.find(selectedKey);
            archivedIterator != store.archivedTiles.end()) {
            if (!restoreArchivedSurfaceFlowTile(newEntry.patch, archivedIterator->second, planetSnapshot, workQueue)) {
                return std::unexpected("Failed to restore archived local surface-flow tile state");
            }
            store.archivedTiles.erase(archivedIterator);
        } else {
            // Always initialize new tiles at t = 0 (baseClock) and catch up deterministically to session time.
            const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(selectedKey, radiusMeters);
            initializeLocalSurfaceFlowPatch(newEntry.patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U,
                                            false);
            newEntry.patch.localElapsedSeconds = 0.0;
        }
        tileIterator = store.tiles.emplace(selectedKey, std::move(newEntry)).first;
        newlyInserted = true;
    }

    auto& entry = tileIterator->second;
    entry.lastAccessSequence = ++store.nextAccessSequence;
    store.activeTileKey = selectedKey;

    if (auto caughtUp = catchUpPatchToSessionTime(store, entry.patch, baseClock, effectiveSessionSeconds,
                                                  targetSubsteps, workQueue);
        !caughtUp) {
        return std::unexpected(std::move(caughtUp.error()));
    }

    if (entry.patch.hasActiveMobileFlow) {
        static_cast<void>(
            publishPersistentSurfaceFlowNeighborhoodSnapshot(store, entry.patch, ++store.nextPatchRevision));
    }

    if (newlyInserted) {
        const bool isActive = entry.patch.hasActiveMobileFlow;
        const std::size_t limit = isActive ? std::max<std::size_t>(1U, store.maximumCachedActiveTiles)
                                           : std::max<std::size_t>(1U, store.maximumCachedInactiveTiles);
        evictAndArchiveOldestTilesAboveLimit(store, isActive, limit, selectedKey);
    }
    return &entry.patch;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepActivePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const simulation::time::SimulationClock& startClock, double deltaSeconds,
    core::WorkQueue* workQueue) {
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    store.sessionElapsedSeconds += deltaSeconds;
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || !activePatch->hasActiveMobileFlow) {
        store.completedCanonicalSubsteps = targetSubsteps;
        if (activePatch != nullptr) {
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = simulation::time::advanceSimulationClock(startClock, deltaSeconds);
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    if (targetSubsteps <= activePatch->completedCanonicalSubsteps) {
        return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                              activePatch->meanAvailableLiquidDepthMeters};
    }

    // Drive active live stepping along the exact same canonical 0.05 s integer tick axis as catch-up.
    const std::uint64_t ticksToRun = targetSubsteps - activePatch->completedCanonicalSubsteps;
    const double canonicalDeltaSeconds = static_cast<double>(ticksToRun) * defaultLocalFlowMaximumSubstepSeconds;
    const simulation::time::SimulationClock canonicalStartClock = activePatch->lastSimulationClock;
    auto coupledGroup = collectSynchronizedCoupledTileGroup(store, *activePatch);
    auto ledger =
        coupledGroup.size() >= 2U
            ? stepCoupledSurfaceFlowTiles(store, coupledGroup, canonicalStartClock, canonicalDeltaSeconds, workQueue)
            : stepLocalSurfaceFlowPatch(*activePatch, canonicalStartClock, canonicalDeltaSeconds,
                                        &store.sharedWorkspace, workQueue, &store.sharedRollbackState, 0U, false);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    store.completedCanonicalSubsteps = activePatch->completedCanonicalSubsteps;
    for (LocalSurfaceFlowPatch* tile : coupledGroup) {
        if (const auto iterator = store.tiles.find(tile->tileKey); iterator != store.tiles.end()) {
            iterator->second.lastAccessSequence = ++store.nextAccessSequence;
        }
    }
    static_cast<void>(publishPersistentSurfaceFlowNeighborhoodSnapshot(store, *activePatch, ++store.nextPatchRevision));
    return ledger;
}

LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(PersistentSurfaceFlowStore& store) noexcept {
    const auto iterator = store.activeTileKey ? store.tiles.find(*store.activeTileKey) : store.tiles.end();
    return iterator != store.tiles.end() ? &iterator->second.patch : nullptr;
}

const LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(const PersistentSurfaceFlowStore& store) noexcept {
    const auto iterator = store.activeTileKey ? store.tiles.find(*store.activeTileKey) : store.tiles.end();
    return iterator != store.tiles.end() ? &iterator->second.patch : nullptr;
}

} // namespace derivean::engine::surfaceFlowPatch
