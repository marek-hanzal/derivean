// Cohesive cold-archive pack/restore and parallel domain tile acquisition (~309 lines): losslessly archives and
// restores evolved tiles (including authoritative EOS albedos) and builds missing domain tiles in parallel.
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

ArchivedSurfaceFlowTileState archiveLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch,
                                                          std::uint64_t lastAccessSequence) {
    const std::size_t cellCount = patch.state.cells.size();
    ArchivedSurfaceFlowTileState archived{};
    archived.tileKey = patch.tileKey;
    archived.gridSideCells = patch.gridSideCells;
    archived.localElapsedSeconds = patch.localElapsedSeconds;
    archived.completedCanonicalSubsteps = patch.completedCanonicalSubsteps;
    archived.lastSimulationClock = patch.lastSimulationClock;
    archived.enableAstronomicalForcing = patch.enableAstronomicalForcing;
    archived.impermeableBorderMask = patch.impermeableBorderMask;
    archived.lastAccessSequence = lastAccessSequence;
    archived.cumulativeLedger = patch.cumulativeLedger;

    archived.cellBedElevationsMeters.resize(cellCount);
    archived.cellMobileDepthsMeters.resize(cellCount);
    archived.cellAccretedBedThicknessesMeters.resize(cellCount);
    archived.cellTemperaturesKelvin.resize(cellCount);
    archived.cellSkinTemperaturesKelvin.resize(cellCount);
    archived.cellCrustThicknessMeters.resize(cellCount);
    archived.cellDensitiesKilogramsPerCubicMeter.resize(cellCount);
    archived.cellLiquidMassFractions.resize(cellCount);
    archived.cellIronFractions = patch.cellIronFractions;
    archived.cellBaseMatteAlbedosRgb = patch.cellBaseMatteAlbedosRgb;
    archived.cellInitialSkinTemperaturesKelvin = patch.cellInitialSkinTemperaturesKelvin;
    archived.edgeUnitDischargesSquareMetersPerSecond = patch.state.edgeUnitDischargesSquareMetersPerSecond;

    const bool hasSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == cellCount;
    const bool hasCrustThicknesses = patch.cellCrustThicknessMeters.size() == cellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        archived.cellBedElevationsMeters[cellIndex] = cell.bedElevationMeters;
        archived.cellMobileDepthsMeters[cellIndex] = cell.mobileDepthMeters;
        archived.cellAccretedBedThicknessesMeters[cellIndex] = cell.accretedBedThicknessMeters;
        archived.cellTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
        archived.cellSkinTemperaturesKelvin[cellIndex] =
            hasSkinTemperatures ? patch.cellSkinTemperaturesKelvin[cellIndex] : cell.temperatureKelvin;
        archived.cellCrustThicknessMeters[cellIndex] = hasCrustThicknesses
                                                           ? patch.cellCrustThicknessMeters[cellIndex]
                                                           : defaultRadiativeConductiveBoundaryLayerMeters;
        archived.cellDensitiesKilogramsPerCubicMeter[cellIndex] = cell.densityKilogramsPerCubicMeter;
        archived.cellLiquidMassFractions[cellIndex] = cell.liquidMassFraction;
    }
    return archived;
}

bool restoreArchivedSurfaceFlowTile(
    LocalSurfaceFlowPatch& patch, const ArchivedSurfaceFlowTileState& archivedState,
    const planetRun::Snapshot& planetSnapshot, core::WorkQueue* workQueue, bool populateBaseOverlay,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter) {
        return false;
    }
    const double radiusMeters = planetSnapshot.sample->matter->reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(archivedState.tileKey, radiusMeters);

    patch = {};
    patch.tileKey = archivedState.tileKey;
    patch.enableAstronomicalForcing = archivedState.enableAstronomicalForcing;
    initializeLocalSurfaceFlowPatch(patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                    populateBaseOverlay, sharedElevationSampler);

    const std::size_t expectedCells = patch.state.cells.size();
    const std::size_t expectedEdges = patch.state.edgeUnitDischargesSquareMetersPerSecond.size();
    if (!patch.hasActiveMobileFlow || patch.gridSideCells != archivedState.gridSideCells ||
        archivedState.cellBedElevationsMeters.size() != expectedCells ||
        archivedState.cellMobileDepthsMeters.size() != expectedCells ||
        archivedState.cellAccretedBedThicknessesMeters.size() != expectedCells ||
        archivedState.cellTemperaturesKelvin.size() != expectedCells ||
        archivedState.cellSkinTemperaturesKelvin.size() != expectedCells ||
        archivedState.cellDensitiesKilogramsPerCubicMeter.size() != expectedCells ||
        archivedState.cellLiquidMassFractions.size() != expectedCells ||
        archivedState.edgeUnitDischargesSquareMetersPerSecond.size() != expectedEdges) {
        return false;
    }

    patch.impermeableBorderMask = archivedState.impermeableBorderMask;
    if (archivedState.cellBaseMatteAlbedosRgb.size() == expectedCells) {
        patch.cellBaseMatteAlbedosRgb = archivedState.cellBaseMatteAlbedosRgb;
    }
    if (archivedState.cellInitialSkinTemperaturesKelvin.size() == expectedCells) {
        patch.cellInitialSkinTemperaturesKelvin = archivedState.cellInitialSkinTemperaturesKelvin;
    }
    patch.cellSkinTemperaturesKelvin.resize(expectedCells);
    patch.cellCrustThicknessMeters.resize(expectedCells);
    const bool hasArchivedCrustThicknesses = archivedState.cellCrustThicknessMeters.size() == expectedCells;
    for (std::size_t cellIndex = 0U; cellIndex < expectedCells; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
        cell.bedElevationMeters = archivedState.cellBedElevationsMeters[cellIndex];
        cell.mobileDepthMeters = archivedState.cellMobileDepthsMeters[cellIndex];
        cell.accretedBedThicknessMeters = archivedState.cellAccretedBedThicknessesMeters[cellIndex];
        cell.temperatureKelvin = archivedState.cellTemperaturesKelvin[cellIndex];
        patch.cellSkinTemperaturesKelvin[cellIndex] = archivedState.cellSkinTemperaturesKelvin[cellIndex];
        patch.cellCrustThicknessMeters[cellIndex] = hasArchivedCrustThicknesses
                                                        ? archivedState.cellCrustThicknessMeters[cellIndex]
                                                        : defaultRadiativeConductiveBoundaryLayerMeters;
        cell.densityKilogramsPerCubicMeter = archivedState.cellDensitiesKilogramsPerCubicMeter[cellIndex];
        cell.liquidMassFraction = archivedState.cellLiquidMassFractions[cellIndex];
    }
    patch.state.edgeUnitDischargesSquareMetersPerSecond = archivedState.edgeUnitDischargesSquareMetersPerSecond;
    patch.localElapsedSeconds = archivedState.localElapsedSeconds;
    patch.completedCanonicalSubsteps = archivedState.completedCanonicalSubsteps;
    patch.lastSimulationClock = archivedState.lastSimulationClock;
    patch.cumulativeLedger = archivedState.cumulativeLedger;
    applyPatchAstronomicalForcing(patch, patch.lastSimulationClock, workQueue);
    markCommittedTileStateDigest(patch);
    return true;
}

std::expected<LocalSurfaceFlowPatch*, std::string> acquireOrRestoreSurfaceFlowTileEntry(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& tileKey, const simulation::time::SimulationClock& baseClock,
    double planetRadiusMeters, core::WorkQueue* workQueue, bool& newlyInsertedInOut, bool populateBaseOverlay,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler) {
    if (const auto existingIterator = store.tiles.find(tileKey); existingIterator != store.tiles.end()) {
        auto& existingPatch = existingIterator->second.patch;
        if (populateBaseOverlay && existingPatch.hasActiveMobileFlow && existingPatch.usesCubeFaceLattice &&
            existingPatch.neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
            std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
            static_cast<void>(
                populateNeighborhoodBaseOverlay(existingPatch, planetSnapshot, columnCache, sharedElevationSampler));
        }
        return &existingPatch;
    }
    PersistentSurfaceFlowTileEntry newEntry{};
    newEntry.patch.tileKey = tileKey;
    if (const auto archivedIterator = store.archivedTiles.find(tileKey);
        archivedIterator != store.archivedTiles.end()) {
        if (!restoreArchivedSurfaceFlowTile(newEntry.patch, archivedIterator->second, planetSnapshot, workQueue,
                                            populateBaseOverlay, sharedElevationSampler)) {
            return std::unexpected("Failed to restore archived local surface-flow tile state");
        }
        store.archivedTiles.erase(archivedIterator);
    } else {
        const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, planetRadiusMeters);
        initializeLocalSurfaceFlowPatch(newEntry.patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                        populateBaseOverlay, sharedElevationSampler);
        newEntry.patch.localElapsedSeconds = 0.0;
        newEntry.patch.completedCanonicalSubsteps = 0U;
    }
    const auto insertedIterator = store.tiles.emplace(tileKey, std::move(newEntry)).first;
    newlyInsertedInOut = true;
    return &insertedIterator->second.patch;
}

std::expected<std::vector<LocalSurfaceFlowPatch*>, std::string> acquireOrRestoreSurfaceFlowDomainEntries(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    std::span<const WorldSurfaceFlowTileKey> domainKeys, const WorldSurfaceFlowTileKey& primaryTileKey,
    const simulation::time::SimulationClock& baseClock, double planetRadiusMeters, core::WorkQueue* workQueue,
    bool& newlyInsertedInOut) {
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
            static_cast<void>(
                populateNeighborhoodBaseOverlay(primaryPatch, planetSnapshot, columnCache, &sharedElevationSampler));
        }
        const auto buildTask = [&](std::size_t taskIndex) {
            PendingBuildTask& task = pendingTasks[taskIndex];
            task.builtEntry.patch.tileKey = task.tileKey;
            if (task.archivedState != nullptr) {
                task.succeeded =
                    restoreArchivedSurfaceFlowTile(task.builtEntry.patch, *task.archivedState, planetSnapshot, nullptr,
                                                   task.populateBaseOverlay, &sharedElevationSampler);
            } else {
                const glm::dvec3 canonicalCenter =
                    computeWorldSurfaceFlowTileCenterDirection(task.tileKey, planetRadiusMeters);
                initializeLocalSurfaceFlowPatch(task.builtEntry.patch, planetSnapshot, canonicalCenter, baseClock,
                                                nullptr, 0U, false, task.populateBaseOverlay, &sharedElevationSampler);
                task.builtEntry.patch.localElapsedSeconds = 0.0;
                task.builtEntry.patch.completedCanonicalSubsteps = 0U;
            }
        };
        if (workQueue == nullptr || pendingTasks.size() <= 1U) {
            for (std::size_t taskIndex = 0U; taskIndex < pendingTasks.size(); ++taskIndex) {
                buildTask(taskIndex);
            }
        } else {
            workQueue->runBatch(pendingTasks.size(), buildTask);
        }
        for (PendingBuildTask& task : pendingTasks) {
            if (!task.succeeded) {
                return std::unexpected("Failed to restore archived local surface-flow tile state");
            }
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

ArchivedSurfaceFlowDomainBundle archivePreparedSurfaceFlowDomainIntoStore(
    PersistentSurfaceFlowStore& store, const PreparedSurfaceFlowDomain& preparedDomain) {
    ArchivedSurfaceFlowDomainBundle bundle{};
    for (const auto& tile : preparedDomain.tiles) {
        if (tile.hasActiveMobileFlow) {
            auto archived = archiveLocalSurfaceFlowPatch(tile, store.nextAccessSequence);
            store.archivedTiles[tile.tileKey] = archived;
            bundle.archivedTiles.emplace(tile.tileKey, std::move(archived));
        }
    }
    for (const auto& [seamKey, discharges] : preparedDomain.seamEdgeDischargesSquareMetersPerSecond) {
        store.seamEdgeDischargesSquareMetersPerSecond[seamKey] = discharges;
        bundle.seamEdgeDischargesSquareMetersPerSecond.emplace(seamKey, discharges);
    }
    for (const auto& [seamKey, records] : preparedDomain.seamFluxHistories) {
        store.seamFluxHistories[seamKey] = records;
        bundle.seamFluxHistories.emplace(seamKey, records);
    }
    return bundle;
}

ArchivedSurfaceFlowDomainBundle extractArchivedSurfaceFlowDomainBundle(const PersistentSurfaceFlowStore& store,
                                                                       const WorldSurfaceFlowTileKey& targetKey,
                                                                       double planetRadiusMeters) {
    ArchivedSurfaceFlowDomainBundle bundle{};
    const auto domainKeys = resolveCanonicalDomainTileKeys(targetKey, planetRadiusMeters);
    for (const auto& memberKey : domainKeys) {
        if (const auto hotIterator = store.tiles.find(memberKey); hotIterator != store.tiles.end()) {
            if (hotIterator->second.patch.hasActiveMobileFlow) {
                bundle.archivedTiles.emplace(
                    memberKey,
                    archiveLocalSurfaceFlowPatch(hotIterator->second.patch, hotIterator->second.lastAccessSequence));
            }
        } else if (const auto coldIterator = store.archivedTiles.find(memberKey);
                   coldIterator != store.archivedTiles.end()) {
            bundle.archivedTiles.emplace(memberKey, coldIterator->second);
        }
    }
    for (std::size_t firstIndex = 0U; firstIndex < domainKeys.size(); ++firstIndex) {
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < domainKeys.size(); ++secondIndex) {
            const WorldSurfaceFlowSeamKey seamKey{
                .firstTileKey = domainKeys[firstIndex],
                .secondTileKey = domainKeys[secondIndex],
            };
            if (const auto dischargeIterator = store.seamEdgeDischargesSquareMetersPerSecond.find(seamKey);
                dischargeIterator != store.seamEdgeDischargesSquareMetersPerSecond.end()) {
                bundle.seamEdgeDischargesSquareMetersPerSecond.emplace(seamKey, dischargeIterator->second);
            }
            if (const auto historyIterator = store.seamFluxHistories.find(seamKey);
                historyIterator != store.seamFluxHistories.end()) {
                bundle.seamFluxHistories.emplace(seamKey, historyIterator->second);
            }
        }
    }
    return bundle;
}

} // namespace derivean::engine::surfaceFlowPatch
