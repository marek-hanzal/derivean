#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void synchronizeTilePhysicalApplyWatermarksOnAcquire(PersistentSurfaceFlowStore& store,
                                                     const WorldSurfaceFlowTileKey& tileKey,
                                                     const ArchivedSurfaceFlowTileState* archivedState) {
    std::erase_if(store.seamLastPhysicallyAppliedSubsteps, [&](const auto& pair) noexcept {
        return pair.first.sourceRunIdentity == store.sourceRunIdentity &&
               pair.first.sourceMatterRevision == store.sourceMatterRevision && pair.first.receiverTileKey == tileKey;
    });
    std::erase_if(store.seamConsumerCursors, [&](const auto& pair) noexcept {
        return pair.first.first == tileKey;
    });
    if (archivedState == nullptr) {
        return;
    }
    for (const auto& [seamKey, appliedSubstep] : archivedState->seamLastPhysicallyAppliedSubsteps) {
        const std::uint64_t restoredSubstep = std::min(appliedSubstep, archivedState->completedCanonicalSubsteps);
        if (restoredSubstep > 0U) {
            store.seamLastPhysicallyAppliedSubsteps[SurfaceFlowSeamApplicationKey{
                .sourceRunIdentity = store.sourceRunIdentity,
                .sourceMatterRevision = store.sourceMatterRevision,
                .receiverTileKey = tileKey,
                .seamKey = seamKey,
            }] = restoredSubstep;
        }
    }
}

} // namespace

std::expected<LocalSurfaceFlowPatch*, std::string> acquireOrRestoreSurfaceFlowTileEntry(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& tileKey, const simulation::time::SimulationClock& baseClock,
    double planetRadiusMeters, core::WorkQueue* workQueue, bool& newlyInsertedInOut, bool populateBaseOverlay,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler, std::stop_token cancellation) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }
    if (const auto existingIterator = store.tiles.find(tileKey); existingIterator != store.tiles.end()) {
        auto& existingPatch = existingIterator->second.patch;
        if (populateBaseOverlay && existingPatch.hasActiveMobileFlow && existingPatch.usesCubeFaceLattice &&
            existingPatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            static_cast<void>(populateNeighborhoodBaseOverlay(existingPatch, planetSnapshot, columnCache,
                                                              sharedElevationSampler, workQueue, cancellation));
            if (cancellation.stop_requested()) {
                return std::unexpected("Surface-flow domain catch-up cancelled");
            }
        }
        return &existingPatch;
    }
    PersistentSurfaceFlowTileEntry newEntry{};
    newEntry.patch.tileKey = tileKey;
    if (const auto archivedIterator = store.archivedTiles.find(tileKey);
        archivedIterator != store.archivedTiles.end()) {
        if (!restoreArchivedSurfaceFlowTile(newEntry.patch, archivedIterator->second, planetSnapshot, workQueue,
                                            populateBaseOverlay, sharedElevationSampler, cancellation)) {
            if (cancellation.stop_requested()) {
                return std::unexpected("Surface-flow domain catch-up cancelled");
            }
            return std::unexpected("Failed to restore archived local surface-flow tile state");
        }
        synchronizeTilePhysicalApplyWatermarksOnAcquire(store, tileKey, &archivedIterator->second);
        store.archivedTiles.erase(archivedIterator);
    } else {
        const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, planetRadiusMeters);
        newEntry.patch.enableAstronomicalForcing = store.enableAstronomicalForcing;
        initializeLocalSurfaceFlowPatch(newEntry.patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                        populateBaseOverlay, sharedElevationSampler, workQueue,
                                        store.initializeWithAmbientOceanWaves, false, cancellation);
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        newEntry.patch.localElapsedSeconds = 0.0;
        newEntry.patch.completedCanonicalSubsteps = 0U;
        synchronizeTilePhysicalApplyWatermarksOnAcquire(store, tileKey, nullptr);
    }
    const auto insertedIterator = store.tiles.emplace(tileKey, std::move(newEntry)).first;
    newlyInsertedInOut = true;
    return &insertedIterator->second.patch;
}

std::expected<std::vector<LocalSurfaceFlowPatch*>, std::string> acquireOrRestoreSurfaceFlowDomainEntries(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    std::span<const WorldSurfaceFlowTileKey> domainKeys, const WorldSurfaceFlowTileKey& primaryTileKey,
    const simulation::time::SimulationClock& baseClock, double planetRadiusMeters, core::WorkQueue* workQueue,
    bool& newlyInsertedInOut, std::stop_token cancellation) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Surface-flow domain catch-up cancelled");
    }

    struct PendingBuildTask {
        WorldSurfaceFlowTileKey tileKey{};
        const ArchivedSurfaceFlowTileState* archivedState = nullptr;
        bool populateBaseOverlay = false;
        PersistentSurfaceFlowTileEntry builtEntry{};
        bool succeeded = true;
    };

    std::vector<PendingBuildTask> pendingTasks;
    pendingTasks.reserve(domainKeys.size());
    bool primaryNeedsOverlay = false;
    for (const WorldSurfaceFlowTileKey& memberKey : domainKeys) {
        const auto existingIterator = store.tiles.find(memberKey);
        if (existingIterator != store.tiles.end()) {
            if (memberKey == primaryTileKey && existingIterator->second.patch.hasActiveMobileFlow &&
                existingIterator->second.patch.usesCubeFaceLattice &&
                existingIterator->second.patch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
                primaryNeedsOverlay = true;
            }
            continue;
        }
        const auto archivedIterator = store.archivedTiles.find(memberKey);
        pendingTasks.push_back(PendingBuildTask{
            .tileKey = memberKey,
            .archivedState = archivedIterator != store.archivedTiles.end() ? &archivedIterator->second : nullptr,
            .populateBaseOverlay = (memberKey == primaryTileKey),
        });
    }

    if (!pendingTasks.empty() || primaryNeedsOverlay) {
        const auto sharedElevationSampler =
            surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot);
        if (primaryNeedsOverlay) {
            auto& primaryPatch = store.tiles.at(primaryTileKey).patch;
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            static_cast<void>(populateNeighborhoodBaseOverlay(primaryPatch, planetSnapshot, columnCache,
                                                              &sharedElevationSampler, workQueue, cancellation));
            if (cancellation.stop_requested()) {
                return std::unexpected("Surface-flow domain catch-up cancelled");
            }
        }
        const auto buildTask = [&](std::size_t taskIndex) {
            if (cancellation.stop_requested()) {
                return;
            }
            PendingBuildTask& task = pendingTasks[taskIndex];
            task.builtEntry.patch.tileKey = task.tileKey;
            if (task.archivedState != nullptr) {
                task.succeeded =
                    restoreArchivedSurfaceFlowTile(task.builtEntry.patch, *task.archivedState, planetSnapshot, nullptr,
                                                   task.populateBaseOverlay, &sharedElevationSampler, cancellation);
            } else {
                const glm::dvec3 canonicalCenter =
                    computeWorldSurfaceFlowTileCenterDirection(task.tileKey, planetRadiusMeters);
                task.builtEntry.patch.enableAstronomicalForcing = store.enableAstronomicalForcing;
                initializeLocalSurfaceFlowPatch(task.builtEntry.patch, planetSnapshot, canonicalCenter, baseClock,
                                                nullptr, 0U, false, task.populateBaseOverlay, &sharedElevationSampler,
                                                nullptr, store.initializeWithAmbientOceanWaves, false, cancellation);
                task.builtEntry.patch.localElapsedSeconds = 0.0;
                task.builtEntry.patch.completedCanonicalSubsteps = 0U;
            }
        };
        if (workQueue == nullptr || pendingTasks.size() <= 1U) {
            for (std::size_t taskIndex = 0U; taskIndex < pendingTasks.size(); ++taskIndex) {
                if (cancellation.stop_requested()) {
                    return std::unexpected("Surface-flow domain catch-up cancelled");
                }
                buildTask(taskIndex);
            }
        } else {
            workQueue->runBatch(pendingTasks.size(), buildTask);
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow domain catch-up cancelled");
        }
        for (PendingBuildTask& task : pendingTasks) {
            if (!task.succeeded) {
                return std::unexpected("Failed to restore archived local surface-flow tile state");
            }
            synchronizeTilePhysicalApplyWatermarksOnAcquire(store, task.tileKey, task.archivedState);
            if (task.archivedState != nullptr) {
                store.archivedTiles.erase(task.tileKey);
            }
            store.tiles.emplace(task.tileKey, std::move(task.builtEntry));
            newlyInsertedInOut = true;
        }
    }

    std::vector<LocalSurfaceFlowPatch*> entries;
    entries.reserve(domainKeys.size());
    for (const WorldSurfaceFlowTileKey& memberKey : domainKeys) {
        entries.push_back(&store.tiles.at(memberKey).patch);
    }
    return entries;
}

} // namespace derivean::engine::surfaceFlowPatch
