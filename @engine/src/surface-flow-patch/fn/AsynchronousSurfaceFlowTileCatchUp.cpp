// Cohesive asynchronous domain catch-up owner (~325 lines): builds, advances, and atomically commits privately
// caught-up canonical coupled fluid domains on the canonical 0.05 s fixed-substep axis.
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

// Four canonical 0.05 s substeps per cancellation check, keeping catch-up rapidly cancellable while remaining
// strictly bitwise identical to synchronous multi-batch catch-up and live stepping.
constexpr std::uint64_t cancellableCatchUpBatchSubsteps = 4U;
// Maximum live session-clock chase beyond the initial request target so slow machines never loop indefinitely.
constexpr double maximumWorkerLiveChaseSeconds = 15.0;

[[nodiscard]] std::expected<void, std::string> advancePrivateDomainTilesToTarget(
    PersistentSurfaceFlowStore& privateStore, std::span<LocalSurfaceFlowPatch* const> activeDomainTiles,
    double safeTargetSeconds, std::stop_token cancellation, core::WorkQueue* workQueue,
    const std::atomic<double>* latestTargetSessionElapsedSeconds) {
    if (activeDomainTiles.empty()) {
        return {};
    }
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);
    const std::uint64_t maximumChaseSubsteps =
        targetSubsteps + computeCanonicalSurfaceFlowSubstepCount(maximumWorkerLiveChaseSeconds);
    const auto resolveDynamicTargetSubsteps = [&]() noexcept {
        double latestSeconds = safeTargetSeconds;
        if (latestTargetSessionElapsedSeconds != nullptr) {
            const double liveSeconds = latestTargetSessionElapsedSeconds->load(std::memory_order_acquire);
            if (std::isfinite(liveSeconds) && liveSeconds > latestSeconds) {
                latestSeconds = liveSeconds;
            }
        }
        return std::min(computeCanonicalSurfaceFlowSubstepCount(latestSeconds), maximumChaseSubsteps);
    };

    while (true) {
        const std::uint64_t dynamicTargetSubsteps = resolveDynamicTargetSubsteps();
        const std::uint64_t currentSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
        if (currentSubsteps >= dynamicTargetSubsteps) {
            break;
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        const std::uint64_t remainingSubsteps = dynamicTargetSubsteps - currentSubsteps;
        const std::uint64_t batchSubsteps = std::min(remainingSubsteps, cancellableCatchUpBatchSubsteps);
        const double batchSeconds = static_cast<double>(batchSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        auto stepped = stepCoupledSurfaceFlowTiles(
            privateStore, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock, batchSeconds, workQueue);
        if (!stepped) {
            return std::unexpected(std::move(stepped.error()));
        }
        if (!(activeDomainTiles.front()->completedCanonicalSubsteps > currentSubsteps)) {
            break;
        }
    }

    const std::uint64_t finalSubsteps = activeDomainTiles.front()->completedCanonicalSubsteps;
    const double finalElapsedSeconds = activeDomainTiles.front()->localElapsedSeconds;
    const auto finalClock = activeDomainTiles.front()->lastSimulationClock;
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        if (!entry.patch.hasActiveMobileFlow) {
            entry.patch.completedCanonicalSubsteps = finalSubsteps;
            entry.patch.localElapsedSeconds = finalElapsedSeconds;
            entry.patch.lastSimulationClock = finalClock;
        }
    }
    return {};
}

} // namespace

std::expected<PreparedSurfaceFlowDomain, std::string> buildAndCatchUpSurfaceFlowDomainPrivately(
    const planetRun::Snapshot& planetSnapshot, const WorldSurfaceFlowTileKey& tileKey,
    std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain, double targetSessionElapsedSeconds,
    std::stop_token cancellation, core::WorkQueue* workQueue,
    const std::atomic<double>* latestTargetSessionElapsedSeconds) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return std::unexpected("Cannot prepare local surface-flow domain without a valid planet snapshot");
    }

    const double radiusMeters = planetSnapshot.sample->matter->reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);
    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(safeTargetSeconds);

    PersistentSurfaceFlowStore privateStore{};
    privateStore.sourceRunIdentity = tileKey.sourceRunIdentity;
    privateStore.sourceMatterRevision = tileKey.sourceMatterRevision;
    if (archivedDomain) {
        privateStore.archivedTiles = std::move(archivedDomain->archivedTiles);
        privateStore.seamEdgeDischargesSquareMetersPerSecond =
            std::move(archivedDomain->seamEdgeDischargesSquareMetersPerSecond);
        privateStore.seamFluxHistories = std::move(archivedDomain->seamFluxHistories);
    }

    bool unusedInserted = false;
    auto primaryTile = acquireOrRestoreSurfaceFlowTileEntry(privateStore, planetSnapshot, tileKey, baseClock,
                                                            radiusMeters, workQueue, unusedInserted);
    if (!primaryTile) {
        return std::unexpected(std::move(primaryTile.error()));
    }
    if (!(*primaryTile)->hasActiveMobileFlow) {
        (*primaryTile)->completedCanonicalSubsteps = targetSubsteps;
        (*primaryTile)->localElapsedSeconds = safeTargetSeconds;
        (*primaryTile)->lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, safeTargetSeconds);
        PreparedSurfaceFlowDomain dryResult{};
        dryResult.activeTileKey = tileKey;
        dryResult.tiles.push_back(std::move(privateStore.tiles.at(tileKey).patch));
        return dryResult;
    }

    const auto domainKeys = resolveCanonicalDomainTileKeys(tileKey, radiusMeters);
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    auto domainEntries = acquireOrRestoreSurfaceFlowDomainEntries(privateStore, planetSnapshot, domainKeys, tileKey,
                                                                  baseClock, radiusMeters, workQueue, unusedInserted);
    if (!domainEntries) {
        return std::unexpected(std::move(domainEntries.error()));
    }
    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(domainEntries->size());
    for (LocalSurfaceFlowPatch* memberPatch : *domainEntries) {
        if (memberPatch->hasActiveMobileFlow) {
            activeDomainTiles.push_back(memberPatch);
        } else {
            memberPatch->completedCanonicalSubsteps = targetSubsteps;
            memberPatch->localElapsedSeconds = safeTargetSeconds;
            memberPatch->lastSimulationClock = simulation::time::advanceSimulationClock(baseClock, safeTargetSeconds);
        }
    }

    if (auto advanced = advancePrivateDomainTilesToTarget(privateStore, activeDomainTiles, safeTargetSeconds,
                                                          cancellation, workQueue, latestTargetSessionElapsedSeconds);
        !advanced) {
        return std::unexpected(std::move(advanced.error()));
    }

    PreparedSurfaceFlowDomain prepared{};
    prepared.activeTileKey = tileKey;
    prepared.tiles.reserve(privateStore.tiles.size());
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        prepared.tiles.push_back(std::move(entry.patch));
    }
    prepared.seamEdgeDischargesSquareMetersPerSecond = std::move(privateStore.seamEdgeDischargesSquareMetersPerSecond);
    prepared.seamFluxHistories = std::move(privateStore.seamFluxHistories);
    return prepared;
}

std::expected<void, std::string> advancePreparedSurfaceFlowDomainPrivately(
    PreparedSurfaceFlowDomain& preparedDomain, double targetSessionElapsedSeconds, std::stop_token cancellation,
    core::WorkQueue* workQueue, const std::atomic<double>* latestTargetSessionElapsedSeconds,
    PersistentSurfaceFlowStore* reusableScratchStore) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    if (preparedDomain.tiles.empty()) {
        return {};
    }
    const double safeTargetSeconds =
        std::max(0.0, std::isfinite(targetSessionElapsedSeconds) ? targetSessionElapsedSeconds : 0.0);

    PersistentSurfaceFlowStore localPrivateStore{};
    PersistentSurfaceFlowStore& privateStore =
        reusableScratchStore != nullptr ? *reusableScratchStore : localPrivateStore;
    privateStore.sourceRunIdentity = preparedDomain.activeTileKey.sourceRunIdentity;
    privateStore.sourceMatterRevision = preparedDomain.activeTileKey.sourceMatterRevision;
    privateStore.coupledStateBufferResident = false;
    privateStore.tiles.clear();
    privateStore.archivedTiles.clear();
    privateStore.deferredOuterSeamKeys.clear();
    privateStore.seamEdgeDischargesSquareMetersPerSecond =
        std::move(preparedDomain.seamEdgeDischargesSquareMetersPerSecond);
    privateStore.seamFluxHistories = std::move(preparedDomain.seamFluxHistories);

    std::vector<LocalSurfaceFlowPatch*> activeDomainTiles;
    activeDomainTiles.reserve(preparedDomain.tiles.size());
    for (auto& tile : preparedDomain.tiles) {
        const WorldSurfaceFlowTileKey memberKey = tile.tileKey;
        auto [iterator, inserted] = privateStore.tiles.insert_or_assign(memberKey, PersistentSurfaceFlowTileEntry{});
        static_cast<void>(inserted);
        iterator->second.patch = std::move(tile);
        if (iterator->second.patch.hasActiveMobileFlow) {
            activeDomainTiles.push_back(&iterator->second.patch);
        }
    }
    preparedDomain.tiles.clear();
    std::ranges::sort(activeDomainTiles,
                      [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                          return first->tileKey < second->tileKey;
                      });

    auto advanced = advancePrivateDomainTilesToTarget(privateStore, activeDomainTiles, safeTargetSeconds, cancellation,
                                                      workQueue, latestTargetSessionElapsedSeconds);
    preparedDomain.tiles.reserve(privateStore.tiles.size());
    for (auto& [memberKey, entry] : privateStore.tiles) {
        static_cast<void>(memberKey);
        preparedDomain.tiles.push_back(std::move(entry.patch));
    }
    preparedDomain.seamEdgeDischargesSquareMetersPerSecond =
        std::move(privateStore.seamEdgeDischargesSquareMetersPerSecond);
    preparedDomain.seamFluxHistories = std::move(privateStore.seamFluxHistories);
    return advanced;
}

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
        store.seamFluxHistories.insert_or_assign(seamKey, std::move(records));
    }

    const auto activeIterator = store.tiles.find(activeKey);
    if (activeIterator == store.tiles.end()) {
        return std::unexpected("Prepared surface-flow domain is missing its active tile");
    }
    store.activeTileKey = activeKey;
    auto& activePatch = activeIterator->second.patch;

    const std::uint64_t targetSubsteps = computeCanonicalSurfaceFlowSubstepCount(store.sessionElapsedSeconds);
    if (activePatch.hasActiveMobileFlow && !activeDomainTiles.empty()) {
        std::ranges::sort(activeDomainTiles,
                          [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                              return first->tileKey < second->tileKey;
                          });
        if (targetSubsteps > activeDomainTiles.front()->completedCanonicalSubsteps) {
            const std::uint64_t residualSubsteps =
                targetSubsteps - activeDomainTiles.front()->completedCanonicalSubsteps;
            const double residualSeconds =
                static_cast<double>(residualSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
            auto stepped = stepCoupledSurfaceFlowTiles(
                store, activeDomainTiles, activeDomainTiles.front()->lastSimulationClock, residualSeconds, workQueue);
            if (!stepped) {
                return std::unexpected(std::move(stepped.error()));
            }
        }
        store.completedCanonicalSubsteps = activePatch.completedCanonicalSubsteps;
        if (activePatch.quiescentAmbientReference.valid) {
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
    }
    return &store.tiles.at(activeKey).patch;
}

} // namespace derivean::engine::surfaceFlowPatch
