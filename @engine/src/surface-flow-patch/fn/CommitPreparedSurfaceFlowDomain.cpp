#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

std::expected<LocalSurfaceFlowPatch*, std::string> commitPreparedPersistentSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, PreparedSurfaceFlowDomain preparedDomain, core::WorkQueue* workQueue,
    const planetRun::Snapshot* planetSnapshot) {
    // Phase 1: Validate active tile, session identity, duplicate keys, and ALL affected seam histories BEFORE
    // mutating any tile, completedCanonicalSubsteps, archive entry, discharge, or seam record (H06 atomic commit).
    const WorldSurfaceFlowTileKey activeKey = preparedDomain.activeTileKey;
    if (store.sourceRunIdentity != activeKey.sourceRunIdentity ||
        store.sourceMatterRevision != activeKey.sourceMatterRevision) {
        return std::unexpected("Prepared surface-flow domain belongs to a stale planet session");
    }
    if (preparedDomain.tiles.empty()) {
        return std::unexpected("Prepared surface-flow domain contains no tiles");
    }

    std::set<WorldSurfaceFlowTileKey> seenTileKeys;
    for (const auto& preparedTile : preparedDomain.tiles) {
        const WorldSurfaceFlowTileKey memberKey = preparedTile.tileKey;
        if (memberKey.sourceRunIdentity != store.sourceRunIdentity ||
            memberKey.sourceMatterRevision != store.sourceMatterRevision) {
            return std::unexpected("Prepared surface-flow domain contains a tile from a stale planet session");
        }
        if (!seenTileKeys.insert(memberKey).second) {
            return std::unexpected("Prepared surface-flow domain contains duplicate tile keys");
        }
    }
    if (!seenTileKeys.contains(activeKey)) {
        return std::unexpected("Prepared surface-flow domain is missing its active tile");
    }

    auto stagedSeamHistories = stageValidatedSeamFluxHistoryMerges(store, preparedDomain.seamFluxHistories);
    if (!stagedSeamHistories) {
        return std::unexpected(std::move(stagedSeamHistories.error()));
    }

    // Phase 2: Commit validated tiles, discharges, seam histories, and deferred obligation metadata atomically.
    if (store.activeTileKey && *store.activeTileKey != activeKey) {
        if (const auto previousIterator = store.tiles.find(*store.activeTileKey);
            previousIterator != store.tiles.end()) {
            previousIterator->second.patch.snapshot.reset();
        }
    }

    const std::uint64_t accessStamp = ++store.nextAccessSequence;
    bool anyInserted = false;
    double radiusMeters = 0.0;
    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(preparedDomain.tiles.size());

    store.coupledStateBufferResident = false;
    for (auto& preparedTile : preparedDomain.tiles) {
        const WorldSurfaceFlowTileKey memberKey = preparedTile.tileKey;
        if (preparedTile.planetRadiusMeters > 0.0) {
            radiusMeters = preparedTile.planetRadiusMeters;
        }
        store.archivedTiles.erase(memberKey);
        auto [tileIterator, inserted] = store.tiles.insert_or_assign(memberKey, PersistentSurfaceFlowTileEntry{});
        anyInserted = anyInserted || inserted;
        tileIterator->second.patch = std::move(preparedTile);
        tileIterator->second.lastAccessSequence = accessStamp;
        store.tileLastKnownCompletedSubsteps[memberKey] = tileIterator->second.patch.completedCanonicalSubsteps;
        if (tileIterator->second.patch.hasActiveMobileFlow) {
            activeDomainTiles.push_back(&tileIterator->second.patch);
        }
    }
    for (auto& [seamKey, discharges] : preparedDomain.seamEdgeDischargesSquareMetersPerSecond) {
        store.seamEdgeDischargesSquareMetersPerSecond.insert_or_assign(seamKey, std::move(discharges));
    }
    for (auto& [seamKey, stagedHistory] : *stagedSeamHistories) {
        store.seamFluxHistories.insert_or_assign(seamKey, std::move(stagedHistory));
    }
    mergeDeferredSeamMetadataIntoStore(store, preparedDomain.seamObligations);

    store.activeTileKey = activeKey;
    auto& activePatch = store.tiles.at(activeKey).patch;

    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    if ((activePatch.hasActiveMobileFlow || activePatch.hasActiveNeighborhoodFlow) && !activeDomainTiles.empty()) {
        auto referenceTile = advanceActiveTilesGroupedByCanonicalDomain(store, activeDomainTiles, radiusMeters,
                                                                        targetSubsteps, workQueue);
        if (!referenceTile) {
            return std::unexpected(std::move(referenceTile.error()));
        }
        if (!activePatch.hasActiveMobileFlow && *referenceTile != nullptr) {
            activePatch.completedCanonicalSubsteps = (*referenceTile)->completedCanonicalSubsteps;
            activePatch.localElapsedSeconds = (*referenceTile)->localElapsedSeconds;
            activePatch.lastSimulationClock = (*referenceTile)->lastSimulationClock;
        }
        store.completedCanonicalSubsteps = activePatch.completedCanonicalSubsteps;
        if (activePatch.hasActiveMobileFlow && activePatch.quiescentAmbientReference.valid) {
            store.lastAmbientOceanReference = activePatch.quiescentAmbientReference;
        }
        if (planetSnapshot != nullptr && activePatch.usesCubeFaceLattice &&
            activePatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            static_cast<void>(
                populateNeighborhoodBaseOverlay(activePatch, *planetSnapshot, columnCache, nullptr, workQueue));
        }
        static_cast<void>(
            publishPersistentSurfaceFlowNeighborhoodSnapshot(store, activePatch, ++store.nextPatchRevision, workQueue));
    } else {
        store.completedCanonicalSubsteps = targetSubsteps;
    }

    if (anyInserted) {
        const bool isActive = activePatch.hasActiveMobileFlow;
        const std::size_t limit = isActive ? std::max<std::size_t>(1U, store.maximumCachedActiveTiles)
                                           : std::max<std::size_t>(1U, store.maximumCachedInactiveTiles);
        evictAndArchiveOldestTilesAboveLimit(store, isActive, limit, activeKey, radiusMeters);
        if (!isActive && activePatch.hasActiveNeighborhoodFlow && !activeDomainTiles.empty()) {
            evictAndArchiveOldestTilesAboveLimit(store, true, std::max<std::size_t>(1U, store.maximumCachedActiveTiles),
                                                 activeDomainTiles.front()->tileKey, radiusMeters);
        }
    }
    return &store.tiles.at(activeKey).patch;
}

} // namespace derivean::engine::surfaceFlowPatch
