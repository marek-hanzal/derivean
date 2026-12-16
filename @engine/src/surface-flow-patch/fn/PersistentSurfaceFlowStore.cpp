// Cohesive persistent world-space surface-flow tile store (~255 lines): manages tile selection, catch-up,
// LRU residency, wavefront stepping, and neighborhood snapshot publication.
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void releaseDormantSnapshotIfDifferent(PersistentSurfaceFlowStore& store,
                                       const WorldSurfaceFlowTileKey& nextKey) noexcept {
    if (!store.activeTileKey || *store.activeTileKey == nextKey) {
        return;
    }
    if (const auto iterator = store.tiles.find(*store.activeTileKey); iterator != store.tiles.end()) {
        iterator->second.patch.snapshot.reset();
    }
}

[[nodiscard]] std::expected<void, std::string> catchUpCoupledDomainToSessionTime(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> activeDomainTiles,
    std::uint64_t targetSubsteps, core::WorkQueue* workQueue) {
    if (activeDomainTiles.empty()) {
        return {};
    }
    const double configuredBatch = (std::isfinite(store.maximumCatchUpSeconds) && store.maximumCatchUpSeconds > 1.0e-9)
                                       ? store.maximumCatchUpSeconds
                                       : defaultLocalFlowMaximumCatchUpSeconds;
    const auto batchBudgetSubsteps =
        static_cast<std::uint64_t>(std::max(1.0, std::floor(configuredBatch / defaultLocalFlowMaximumSubstepSeconds)));
    while (activeDomainTiles.front()->completedCanonicalSubsteps < targetSubsteps) {
        const std::uint64_t currentSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
        const std::uint64_t batchSubsteps = std::min(targetSubsteps - currentSubsteps, batchBudgetSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        auto stepped = stepCoupledSurfaceFlowTiles(
            store, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock, batchSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(activeDomainTiles.front()->completedCanonicalSubsteps > currentSubsteps)) {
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
    store.lastAmbientOceanReference = {};
    store.cachedCoupledDomainLayout = {};
    store.cachedCoupledDomainGraph = {};
    store.coupledStateBufferResident = false;
    store.residentCoupledTilePointers.clear();
    store.residentCoupledTileDigests.clear();
    store.residentCoupledTileSubsteps.clear();
    store.residentCoupledTileElapsedSeconds.clear();
    store.tiles.clear();
    store.archivedTiles.clear();
    store.seamEdgeDischargesSquareMetersPerSecond.clear();
    store.seamFluxHistories.clear();
    store.deferredOuterSeamKeys.clear();
}

bool synchronizePersistentSurfaceFlowStoreSession(PersistentSurfaceFlowStore& store, std::uint64_t sourceRunIdentity,
                                                  std::uint64_t sourceMatterRevision) noexcept {
    if (store.sourceRunIdentity == sourceRunIdentity && store.sourceMatterRevision == sourceMatterRevision) {
        return false;
    }
    clearPersistentSurfaceFlowStore(store);
    store.sourceRunIdentity = sourceRunIdentity;
    store.sourceMatterRevision = sourceMatterRevision;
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

    const WorldSurfaceFlowTileKey selectedKey =
        quantizeWorldSurfaceFlowTileKey(planetSnapshot.runIdentity, matterRevision, normalizedTarget, radiusMeters);
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    releaseDormantSnapshotIfDifferent(store, selectedKey);

    bool newlyInserted = false;
    auto selectedPatch = acquireOrRestoreSurfaceFlowTileEntry(store, planetSnapshot, selectedKey, baseClock,
                                                              radiusMeters, workQueue, newlyInserted);
    if (!selectedPatch) {
        return std::unexpected(std::move(selectedPatch.error()));
    }

    store.activeTileKey = selectedKey;
    const std::uint64_t accessStamp = ++store.nextAccessSequence;
    store.tiles.at(selectedKey).lastAccessSequence = accessStamp;

    if (!(*selectedPatch)->hasActiveMobileFlow) {
        (*selectedPatch)->completedCanonicalSubsteps = targetSubsteps;
        (*selectedPatch)->localElapsedSeconds = effectiveSessionSeconds;
        (*selectedPatch)->lastSimulationClock =
            simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
        if (newlyInserted) {
            evictAndArchiveOldestTilesAboveLimit(
                store, false, std::max<std::size_t>(1U, store.maximumCachedInactiveTiles), selectedKey, radiusMeters);
        }
        return *selectedPatch;
    }
    const auto domainKeys = resolveCanonicalDomainTileKeys(selectedKey, radiusMeters);
    auto domainEntries = acquireOrRestoreSurfaceFlowDomainEntries(store, planetSnapshot, domainKeys, selectedKey,
                                                                  baseClock, radiusMeters, workQueue, newlyInserted);
    if (!domainEntries) {
        return std::unexpected(std::move(domainEntries.error()));
    }
    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(domainEntries->size());
    for (LocalSurfaceFlowPatch* memberPatch : *domainEntries) {
        store.tiles.at(memberPatch->tileKey).lastAccessSequence = accessStamp;
        if (memberPatch->hasActiveMobileFlow) {
            activeDomainTiles.push_back(memberPatch);
        } else {
            memberPatch->completedCanonicalSubsteps = targetSubsteps;
            memberPatch->localElapsedSeconds = effectiveSessionSeconds;
            memberPatch->lastSimulationClock =
                simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
        }
    }
    if (auto caughtUp = catchUpCoupledDomainToSessionTime(store, activeDomainTiles, targetSubsteps, workQueue);
        !caughtUp) {
        return std::unexpected(std::move(caughtUp.error()));
    }
    auto& activePatch = store.tiles.at(selectedKey).patch;
    if (activePatch.quiescentAmbientReference.valid) {
        store.lastAmbientOceanReference = activePatch.quiescentAmbientReference;
    }
    static_cast<void>(
        publishPersistentSurfaceFlowNeighborhoodSnapshot(store, activePatch, ++store.nextPatchRevision, workQueue));
    if (newlyInserted) {
        store.coupledStateBufferResident = false;
        evictAndArchiveOldestTilesAboveLimit(store, true, std::max<std::size_t>(1U, store.maximumCachedActiveTiles),
                                             selectedKey, radiusMeters);
    }
    return &store.tiles.at(selectedKey).patch;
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
    auto coupledGroup = collectSynchronizedCoupledTileGroup(store, *activePatch, workQueue);
    auto ledger =
        stepCoupledSurfaceFlowTiles(store, coupledGroup, canonicalStartClock, canonicalDeltaSeconds, workQueue, true);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    store.completedCanonicalSubsteps = activePatch->completedCanonicalSubsteps;
    const std::uint64_t accessStamp = ++store.nextAccessSequence;
    for (LocalSurfaceFlowPatch* tile : coupledGroup) {
        if (const auto iterator = store.tiles.find(tile->tileKey); iterator != store.tiles.end()) {
            iterator->second.lastAccessSequence = accessStamp;
        }
    }
    static_cast<void>(
        publishPersistentSurfaceFlowNeighborhoodSnapshot(store, *activePatch, ++store.nextPatchRevision, workQueue));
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
