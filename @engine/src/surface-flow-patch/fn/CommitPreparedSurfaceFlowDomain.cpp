#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/LocalizedNeighborhoodSurfaceFlowDomains.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

std::expected<LocalSurfaceFlowPatch*, std::string> commitPreparedPersistentSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, PreparedSurfaceFlowDomain preparedDomain, core::WorkQueue* workQueue,
    const planetRun::Snapshot* planetSnapshot) {
    const WorldSurfaceFlowTileKey activeKey = preparedDomain.activeTileKey;
    if (store.sourceRunIdentity != activeKey.sourceRunIdentity ||
        store.sourceMatterRevision != activeKey.sourceMatterRevision) {
        return std::unexpected("Prepared surface-flow domain belongs to a stale planet session");
    }
    if (preparedDomain.tiles.empty()) {
        return std::unexpected("Prepared surface-flow domain contains no tiles");
    }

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
        if (tileIterator->second.patch.hasActiveMobileFlow) {
            activeDomainTiles.push_back(&tileIterator->second.patch);
        }
    }
    for (auto& [seamKey, discharges] : preparedDomain.seamEdgeDischargesSquareMetersPerSecond) {
        store.seamEdgeDischargesSquareMetersPerSecond.insert_or_assign(seamKey, std::move(discharges));
    }
    for (auto& [seamKey, records] : preparedDomain.seamFluxHistories) {
        auto [iterator, inserted] = store.seamFluxHistories.try_emplace(seamKey);
        if (inserted) {
            iterator->second = std::move(records);
        } else if (auto merged = mergeSeamFluxHistoryChannel(iterator->second, records); !merged) {
            return std::unexpected(std::move(merged.error()));
        }
    }

    const auto activeIterator = store.tiles.find(activeKey);
    if (activeIterator == store.tiles.end()) {
        return std::unexpected("Prepared surface-flow domain is missing its active tile");
    }
    store.activeTileKey = activeKey;
    auto& activePatch = activeIterator->second.patch;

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
            static_cast<void>(populateNeighborhoodBaseOverlay(activePatch, *planetSnapshot, columnCache));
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
