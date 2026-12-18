// Cohesive persistent surface-flow store session lifecycle and stepping orchestrator (~253 lines).
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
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
    if (const auto iterator = store.tiles.find(*store.activeTileKey); iterator != store.tiles.end()) {
        iterator->second.patch.snapshot.reset();
    }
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
    store.seamConsumerCursors.clear();
    store.seamLastPhysicallyAppliedSubsteps.clear();
    store.deferredOuterSeamKeys.clear();
    store.seamFirstMandatorySubsteps.clear();
    store.seamPendingReceiverMasks.clear();
    store.tileLastKnownCompletedSubsteps.clear();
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
    if (activePersistentSurfaceFlowTile(store) == nullptr || !(planetRadiusMeters > 0.0)) {
        return true;
    }
    const double directionLength = glm::length(currentDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return false;
    }
    const WorldSurfaceFlowTileKey canonicalKey =
        quantizeWorldSurfaceFlowTileKey(store.sourceRunIdentity, store.sourceMatterRevision,
                                        currentDirectionUnit / directionLength, planetRadiusMeters);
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
        return selectDryTileNeighborhoodSurfaceFlow(store, planetSnapshot, selectedKey, baseClock, radiusMeters,
                                                    targetSubsteps, effectiveSessionSeconds, accessStamp, newlyInserted,
                                                    workQueue);
    }

    const auto domainKeys = resolveCanonicalDomainTileKeys(selectedKey, radiusMeters);
    auto activeDomainTiles = acquireAndCatchUpCanonicalSurfaceFlowDomain(
        store, planetSnapshot, selectedKey, selectedKey, baseClock, radiusMeters, targetSubsteps,
        effectiveSessionSeconds, accessStamp, workQueue, newlyInserted);
    if (!activeDomainTiles) {
        return std::unexpected(std::move(activeDomainTiles.error()));
    }
    auto& activePatch = store.tiles.at(selectedKey).patch;
    activePatch.hasActiveNeighborhoodFlow = true;

    if (isLocalizedFluidPatchRegion(activePatch, domainKeys, activeDomainTiles->size())) {
        const WorldSurfaceFlowTileKey activeDomainKey = canonicalDomainIdentityKey(selectedKey, radiusMeters);
        const auto adjacentWetDomains = collectWetNeighborDomainKeysFromBaseOverlay(activePatch, activeDomainKey);
        for (const auto& target : adjacentWetDomains) {
            auto adjacentActiveTiles = acquireAndCatchUpCanonicalSurfaceFlowDomain(
                store, planetSnapshot, target.representativeTileKey, WorldSurfaceFlowTileKey{}, baseClock, radiusMeters,
                targetSubsteps, effectiveSessionSeconds, accessStamp, workQueue, newlyInserted);
            if (!adjacentActiveTiles) {
                return std::unexpected(std::move(adjacentActiveTiles.error()));
            }
        }
    }

    auto& finalizedActivePatch = store.tiles.at(selectedKey).patch;
    if (finalizedActivePatch.quiescentAmbientReference.valid) {
        store.lastAmbientOceanReference = finalizedActivePatch.quiescentAmbientReference;
    }
    static_cast<void>(publishPersistentSurfaceFlowNeighborhoodSnapshot(store, finalizedActivePatch,
                                                                       ++store.nextPatchRevision, workQueue));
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
    if (activePatch == nullptr || (!activePatch->hasActiveMobileFlow && !activePatch->hasActiveNeighborhoodFlow)) {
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

    bool useLocalizedNeighborhoodMultiDomainStep = !activePatch->hasActiveMobileFlow;
    if (activePatch->hasActiveMobileFlow && activePatch->usesCubeFaceLattice) {
        const auto domainKeys = resolveCanonicalDomainTileKeys(activePatch->tileKey, activePatch->planetRadiusMeters);
        std::size_t activeInDomainCount = 0U;
        for (const auto& memberKey : domainKeys) {
            if (const auto iterator = store.tiles.find(memberKey);
                iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
                ++activeInDomainCount;
            }
        }
        useLocalizedNeighborhoodMultiDomainStep =
            isLocalizedFluidPatchRegion(*activePatch, domainKeys, activeInDomainCount);
    }

    if (useLocalizedNeighborhoodMultiDomainStep) {
        auto wetDomainGroups = collectSynchronizedNeighborhoodWetDomainGroups(store, *activePatch);
        if (wetDomainGroups.empty()) {
            store.completedCanonicalSubsteps = targetSubsteps;
            activePatch->completedCanonicalSubsteps = targetSubsteps;
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            activePatch->lastSimulationClock = simulation::time::advanceSimulationClock(startClock, deltaSeconds);
            return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                                  activePatch->meanAvailableLiquidDepthMeters};
        }
        if (wetDomainGroups.size() > 1U || !activePatch->hasActiveMobileFlow) {
            return stepLocalizedNeighborhoodWetSurfaceFlowDomains(store, *activePatch, wetDomainGroups, targetSubsteps,
                                                                  workQueue);
        }
    }

    if (targetSubsteps <= activePatch->completedCanonicalSubsteps) {
        return simulation::surfaceFlow::SurfaceFlowLedger{.availableLiquidDepthMeters =
                                                              activePatch->meanAvailableLiquidDepthMeters};
    }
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
