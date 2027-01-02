#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/RekeyPersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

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
    store.hasEpochClock = false;
    store.lastEpochTimestamp = {};
    store.lastEpochTimeMode = simulation::time::TimeMode::DeepTime;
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

PersistentSurfaceFlowSessionSynchronizationResult synchronizePersistentSurfaceFlowStoreForSnapshot(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    double rebasedAstronomicalClockOffsetSeconds) {
    const auto* columns = planetSnapshot.columns();
    if (columns == nullptr || !planetSnapshot.sample) {
        clearPersistentSurfaceFlowStore(store);
        return PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch;
    }
    const std::uint64_t nextRunIdentity = planetSnapshot.runIdentity;
    const std::uint64_t nextMatterRevision = columns->revision;
    const auto nextTimestamp =
        liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(planetSnapshot.sample->time.elapsedSeconds);
    const auto nextTimeMode = planetSnapshot.sample->time.mode;

    if (store.sourceRunIdentity == nextRunIdentity && store.sourceMatterRevision == nextMatterRevision) {
        if (!store.hasEpochClock) {
            store.hasEpochClock = true;
            store.lastEpochTimestamp = nextTimestamp;
            store.lastEpochTimeMode = nextTimeMode;
            return PersistentSurfaceFlowSessionSynchronizationResult::Unchanged;
        }
        const bool sameRevisionClockJumped = liveSurfaceTime::isGeologicalEpochJump(
            true, store.hasEpochClock, store.lastEpochTimestamp, nextTimestamp, nextTimeMode, false);
        if (!sameRevisionClockJumped) {
            store.lastEpochTimestamp = nextTimestamp;
            store.lastEpochTimeMode = nextTimeMode;
            return PersistentSurfaceFlowSessionSynchronizationResult::Unchanged;
        }
    }

    const bool sameRun = store.sourceRunIdentity != 0U && store.sourceRunIdentity == nextRunIdentity;
    const bool geologicalJump =
        !sameRun || !store.hasEpochClock ||
        liveSurfaceTime::isGeologicalEpochJump(true, store.hasEpochClock, store.lastEpochTimestamp, nextTimestamp,
                                               nextTimeMode, store.sourceMatterRevision != nextMatterRevision);
    if (!geologicalJump && nextTimeMode == simulation::time::TimeMode::DayTime) {
        const auto nextBaseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
        rekeyPersistentSurfaceFlowStoreForDayTimeAdvance(store, nextMatterRevision, nextTimestamp, nextBaseClock,
                                                         rebasedAstronomicalClockOffsetSeconds);
        return PersistentSurfaceFlowSessionSynchronizationResult::PreservedAcrossDayTime;
    }

    clearPersistentSurfaceFlowStore(store);
    store.sourceRunIdentity = nextRunIdentity;
    store.sourceMatterRevision = nextMatterRevision;
    store.hasEpochClock = true;
    store.lastEpochTimestamp = nextTimestamp;
    store.lastEpochTimeMode = nextTimeMode;
    return PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch;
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
    const auto* columns = planetSnapshot.columns();
    if (columns == nullptr || !columns->grid) {
        return std::unexpected("Cannot select local surface-flow tile without a valid planet snapshot");
    }

    const std::uint64_t matterRevision = columns->revision;
    const double radiusMeters = planetSnapshot.reference.meanSurfaceRadiusMeters;
    const double sanitizedRequestedSeconds =
        std::max(0.0, std::isfinite(currentSessionElapsedSeconds) ? currentSessionElapsedSeconds : 0.0);
    const auto synchronizationResult =
        synchronizePersistentSurfaceFlowStoreForSnapshot(store, planetSnapshot, sanitizedRequestedSeconds);
    const bool sessionReset =
        synchronizationResult == PersistentSurfaceFlowSessionSynchronizationResult::ResetForGeologicalEpoch;
    const double effectiveSessionSeconds =
        sessionReset ? 0.0 : std::max(store.sessionElapsedSeconds, sanitizedRequestedSeconds);
    store.sessionElapsedSeconds = effectiveSessionSeconds;
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(effectiveSessionSeconds);
    store.completedCanonicalSubsteps = std::max(store.completedCanonicalSubsteps, targetSubsteps);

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

LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(PersistentSurfaceFlowStore& store) noexcept {
    const auto iterator = store.activeTileKey ? store.tiles.find(*store.activeTileKey) : store.tiles.end();
    return iterator != store.tiles.end() ? &iterator->second.patch : nullptr;
}

const LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(const PersistentSurfaceFlowStore& store) noexcept {
    const auto iterator = store.activeTileKey ? store.tiles.find(*store.activeTileKey) : store.tiles.end();
    return iterator != store.tiles.end() ? &iterator->second.patch : nullptr;
}

} // namespace derivean::engine::surfaceFlowPatch
