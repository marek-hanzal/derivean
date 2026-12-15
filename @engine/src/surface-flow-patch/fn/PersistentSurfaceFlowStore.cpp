#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void ensureSharedTileGraph(PersistentSurfaceFlowStore& store) {
    const std::size_t expectedCells = static_cast<std::size_t>(defaultLocalFlowGridSideCells) *
                                      static_cast<std::size_t>(defaultLocalFlowGridSideCells);
    if (store.sharedGraph && store.sharedGraph->cellAreasSquareMeters.size() == expectedCells) {
        return;
    }
    auto builtGraph = simulation::surfaceFlow::buildRegularGridSurfaceFlowGraph(
        defaultLocalFlowGridSideCells, defaultLocalFlowGridSideCells, defaultLocalFlowCellSpacingMeters);
    if (builtGraph) {
        store.sharedGraph = std::make_shared<const simulation::surfaceFlow::SurfaceFlowGraph>(std::move(*builtGraph));
    }
}

void evictOldestTilesAboveLimit(PersistentSurfaceFlowStore& store, bool targetActiveState, std::size_t limit,
                                const WorldSurfaceFlowTileKey& protectedKey) noexcept {
    while (true) {
        std::size_t matchingCount = 0U;
        auto oldestIterator = store.tiles.end();
        for (auto iterator = store.tiles.begin(); iterator != store.tiles.end(); ++iterator) {
            if (iterator->second.patch.hasActiveMobileFlow != targetActiveState) {
                continue;
            }
            ++matchingCount;
            if (iterator->first == protectedKey) {
                continue;
            }
            if (oldestIterator == store.tiles.end() ||
                iterator->second.lastAccessSequence < oldestIterator->second.lastAccessSequence) {
                oldestIterator = iterator;
            }
        }
        if (matchingCount <= limit || oldestIterator == store.tiles.end()) {
            return;
        }
        if (targetActiveState) {
            ++store.evictedActiveTileCount;
        }
        store.tiles.erase(oldestIterator);
    }
}

[[nodiscard]] bool withinTileSwitchRadius(const LocalSurfaceFlowPatch& patch, glm::dvec3 normalizedDirection,
                                          double planetRadiusMeters) noexcept {
    const double cosineAngle = std::clamp(glm::dot(patch.centerDirectionUnit, normalizedDirection), -1.0, 1.0);
    return planetRadiusMeters * std::acos(cosineAngle) <= defaultLocalFlowTileSwitchDistanceMeters;
}

void releaseDormantSnapshotIfDifferent(PersistentSurfaceFlowStore& store,
                                       const WorldSurfaceFlowTileKey& nextKey) noexcept {
    if (!store.activeTileKey || *store.activeTileKey == nextKey) {
        return;
    }
    if (const auto previousIterator = store.tiles.find(*store.activeTileKey); previousIterator != store.tiles.end()) {
        previousIterator->second.patch.snapshot.reset();
    }
}

} // namespace

void clearPersistentSurfaceFlowStore(PersistentSurfaceFlowStore& store) noexcept {
    store.sourceRunIdentity = 0U;
    store.sourceMatterRevision = 0U;
    store.sessionElapsedSeconds = 0.0;
    store.activeTileKey.reset();
    store.tiles.clear();
}

bool synchronizePersistentSurfaceFlowStoreSession(PersistentSurfaceFlowStore& store, std::uint64_t sourceRunIdentity,
                                                  std::uint64_t sourceMatterRevision) noexcept {
    if (store.sourceRunIdentity == sourceRunIdentity && store.sourceMatterRevision == sourceMatterRevision) {
        return false;
    }
    store.tiles.clear();
    store.activeTileKey.reset();
    store.sourceRunIdentity = sourceRunIdentity;
    store.sourceMatterRevision = sourceMatterRevision;
    store.sessionElapsedSeconds = 0.0;
    return true;
}

bool shouldSwitchPersistentSurfaceFlowTile(const PersistentSurfaceFlowStore& store, glm::dvec3 currentDirectionUnit,
                                           double planetRadiusMeters, bool forceCanonicalSelection) noexcept {
    const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || !(planetRadiusMeters > 0.0)) {
        return true;
    }
    const double directionLength = glm::length(currentDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return false;
    }
    const glm::dvec3 normalized = currentDirectionUnit / directionLength;
    if (!forceCanonicalSelection && withinTileSwitchRadius(*activePatch, normalized, planetRadiusMeters)) {
        return false;
    }
    const WorldSurfaceFlowTileKey canonicalKey = quantizeWorldSurfaceFlowTileKey(
        store.sourceRunIdentity, store.sourceMatterRevision, normalized, planetRadiusMeters);
    return !store.activeTileKey || *store.activeTileKey != canonicalKey;
}

std::expected<LocalSurfaceFlowPatch*, std::string> selectOrAcquirePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot, glm::dvec3 targetDirectionUnit,
    double currentSessionElapsedSeconds, bool forceCanonicalSelection, core::WorkQueue* workQueue) {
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

    ensureSharedTileGraph(store);

    const double directionLength = glm::length(targetDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return std::unexpected("Target direction for local surface-flow tile must be finite and nonzero");
    }
    const glm::dvec3 normalizedTarget = targetDirectionUnit / directionLength;

    WorldSurfaceFlowTileKey selectedKey =
        quantizeWorldSurfaceFlowTileKey(planetSnapshot.runIdentity, matterRevision, normalizedTarget, radiusMeters);
    if (!forceCanonicalSelection) {
        if (const LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
            activePatch != nullptr && withinTileSwitchRadius(*activePatch, normalizedTarget, radiusMeters)) {
            selectedKey = *store.activeTileKey;
        }
    }

    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    releaseDormantSnapshotIfDifferent(store, selectedKey);

    if (const auto cachedIterator = store.tiles.find(selectedKey); cachedIterator != store.tiles.end()) {
        auto& entry = cachedIterator->second;
        entry.lastAccessSequence = ++store.nextAccessSequence;
        store.activeTileKey = selectedKey;
        const double catchUpSeconds = effectiveSessionSeconds - entry.patch.localElapsedSeconds;
        bool republished = false;
        if (entry.patch.hasActiveMobileFlow && catchUpSeconds > 1.0e-9) {
            const double boundedCatchUp = std::min(catchUpSeconds, std::max(0.0, store.maximumCatchUpSeconds));
            if (boundedCatchUp > 1.0e-9) {
                auto stepped = stepLocalSurfaceFlowPatch(entry.patch, entry.patch.lastSimulationClock, boundedCatchUp,
                                                         &store.sharedWorkspace, workQueue, &store.sharedRollbackState,
                                                         ++store.nextPatchRevision);
                if (!stepped) {
                    return std::unexpected(std::move(stepped.error()));
                }
                republished = true;
            }
        }
        entry.patch.localElapsedSeconds = effectiveSessionSeconds;
        if (!entry.patch.hasActiveMobileFlow || catchUpSeconds > store.maximumCatchUpSeconds) {
            entry.patch.lastSimulationClock =
                simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
        }
        if (entry.patch.hasActiveMobileFlow && !republished) {
            static_cast<void>(publishLocalSurfaceFlowSnapshot(entry.patch, ++store.nextPatchRevision));
        }
        return &entry.patch;
    }

    const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(selectedKey, radiusMeters);
    PersistentSurfaceFlowTileEntry newEntry{};
    newEntry.patch.tileKey = selectedKey;
    newEntry.lastAccessSequence = ++store.nextAccessSequence;

    const auto liveClock = simulation::time::advanceSimulationClock(baseClock, effectiveSessionSeconds);
    initializeLocalSurfaceFlowPatch(newEntry.patch, planetSnapshot, canonicalCenter, liveClock, store.sharedGraph,
                                    ++store.nextPatchRevision);
    newEntry.patch.localElapsedSeconds = effectiveSessionSeconds;

    auto [insertedIterator, _] = store.tiles.emplace(selectedKey, std::move(newEntry));
    store.activeTileKey = selectedKey;
    const bool isActive = insertedIterator->second.patch.hasActiveMobileFlow;
    const std::size_t limit = isActive ? std::max<std::size_t>(1U, store.maximumCachedActiveTiles)
                                       : std::max<std::size_t>(1U, store.maximumCachedInactiveTiles);
    evictOldestTilesAboveLimit(store, isActive, limit, selectedKey);
    return &insertedIterator->second.patch;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepActivePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const simulation::time::SimulationClock& startClock, double deltaSeconds,
    core::WorkQueue* workQueue) {
    if (!std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }
    LocalSurfaceFlowPatch* activePatch = activePersistentSurfaceFlowTile(store);
    if (activePatch == nullptr || !activePatch->hasActiveMobileFlow) {
        store.sessionElapsedSeconds += deltaSeconds;
        if (activePatch != nullptr) {
            activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
            return simulation::surfaceFlow::SurfaceFlowLedger{
                .availableLiquidDepthMeters = activePatch->meanAvailableLiquidDepthMeters,
            };
        }
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }

    auto ledger = stepLocalSurfaceFlowPatch(*activePatch, startClock, deltaSeconds, &store.sharedWorkspace, workQueue,
                                            &store.sharedRollbackState, ++store.nextPatchRevision);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    store.sessionElapsedSeconds += deltaSeconds;
    activePatch->localElapsedSeconds = store.sessionElapsedSeconds;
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
