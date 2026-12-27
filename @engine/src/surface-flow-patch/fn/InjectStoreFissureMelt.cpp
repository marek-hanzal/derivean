#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"

#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PopulateLocalSurfaceFlowPatchCells.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <glm/geometric.hpp>
#include <map>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

bool injectEmergentFissureMeltIntoPersistentSurfaceFlowStore(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot* planetSnapshot,
    const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, core::WorkQueue* workQueue,
    double* transferredMassKilogramsOut, double* transferredEnthalpyJoulesOut,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback) {
    if (fissure.meltTransferredToSurfaceFlow || !transaction.authorized ||
        !(transaction.withdrawnVolumeCubicMeters > 0.0) || !(transaction.withdrawnMassKilograms > 0.0)) {
        return false;
    }

    struct StagedTilePreparation {
        WorldSurfaceFlowTileKey tileKey{};
        std::uint64_t preInjectionDigest = 0U;
        bool freshlyInserted = false;
        bool restoredFromArchive = false;
        bool reinitializedDryScaffold = false;
    };

    std::vector<StagedTilePreparation> stagedTiles;
    double fallbackRadiusMeters = fissure.planetRadiusMeters;
    if (planetSnapshot != nullptr && planetSnapshot->columns() != nullptr &&
        planetSnapshot->columns()->grid != nullptr && planetSnapshot->sample != nullptr &&
        (store.sourceRunIdentity == 0U || store.sourceRunIdentity == planetSnapshot->runIdentity)) {
        if (store.sourceRunIdentity == 0U) {
            static_cast<void>(
                synchronizePersistentSurfaceFlowStoreForSnapshot(store, *planetSnapshot, store.sessionElapsedSeconds));
        }
        const double radiusMeters = fissure.planetRadiusMeters > 0.0
                                        ? fissure.planetRadiusMeters
                                        : planetSnapshot->reference.meanSurfaceRadiusMeters;
        fallbackRadiusMeters = radiusMeters;
        const double tipAngularOffset = std::max(fissure.halfLengthMeters, 0.0) / std::max(radiusMeters, 1.0);
        const std::array<glm::dvec3, 3U> sampleDirections{{
            glm::normalize(fissure.centerDirectionUnit),
            glm::normalize(fissure.centerDirectionUnit + fissure.strikeAxisUnit * tipAngularOffset),
            glm::normalize(fissure.centerDirectionUnit - fissure.strikeAxisUnit * tipAngularOffset),
        }};
        const auto baseClock = planetSnapshot->sample->time.elapsedSeconds.toSimulationClock();
        const auto rebasedClock = simulation::time::advanceSimulationClock(baseClock, store.sessionElapsedSeconds);
        for (const glm::dvec3& direction : sampleDirections) {
            const WorldSurfaceFlowTileKey tileKey = quantizeWorldSurfaceFlowTileKey(
                store.sourceRunIdentity, store.sourceMatterRevision, direction, radiusMeters);
            const bool alreadyStaged =
                std::ranges::any_of(stagedTiles, [&](const StagedTilePreparation& entry) noexcept {
                    return entry.tileKey == tileKey;
                });
            if (alreadyStaged) {
                continue;
            }
            const bool isActiveTile = store.activeTileKey && *store.activeTileKey == tileKey;
            auto iterator = store.tiles.find(tileKey);
            bool freshlyInserted = false;
            bool restoredFromArchive = false;
            bool reinitializedDryScaffold = false;
            if (iterator == store.tiles.end() && store.archivedTiles.contains(tileKey)) {
                bool acquiredNew = false;
                auto restored = acquireOrRestoreSurfaceFlowTileEntry(
                    store, *planetSnapshot, tileKey, baseClock, radiusMeters, workQueue, acquiredNew, isActiveTile);
                if (!restored) {
                    continue;
                }
                iterator = store.tiles.find(tileKey);
                restoredFromArchive = acquiredNew;
            } else if (iterator == store.tiles.end()) {
                iterator = store.tiles.emplace(tileKey, PersistentSurfaceFlowTileEntry{}).first;
                freshlyInserted = true;
            }

            auto& patch = iterator->second.patch;
            if (!isValidMeltReceivableSurfaceFlowPatch(&patch)) {
                reinitializedDryScaffold = !freshlyInserted && !restoredFromArchive;
                patch.tileKey = tileKey;
                patch.enableAstronomicalForcing = store.enableAstronomicalForcing;
                const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters);
                initializeLocalSurfaceFlowPatch(patch, *planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                                isActiveTile, nullptr, workQueue, store.initializeWithAmbientOceanWaves,
                                                true);
                patch.tileKey = tileKey;
                patch.sourceRunIdentity = store.sourceRunIdentity;
                patch.sourceMatterRevision = store.sourceMatterRevision;
                patch.completedCanonicalSubsteps = store.completedCanonicalSubsteps;
                patch.localElapsedSeconds = store.sessionElapsedSeconds;
                patch.lastSimulationClock = rebasedClock;
                store.tileLastKnownCompletedSubsteps[tileKey] = store.completedCanonicalSubsteps;
            }
            iterator->second.lastAccessSequence = ++store.nextAccessSequence;
            stagedTiles.push_back(StagedTilePreparation{
                .tileKey = tileKey,
                .preInjectionDigest = patch.lastCommittedStateDigest,
                .freshlyInserted = freshlyInserted,
                .restoredFromArchive = restoredFromArchive,
                .reinitializedDryScaffold = reinitializedDryScaffold,
            });
        }
    }

    std::vector<LocalSurfaceFlowPatch*> residentPatches;
    residentPatches.reserve(store.tiles.size());
    for (auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        residentPatches.push_back(&entry.patch);
    }
    const bool injected = injectEmergentFissureMeltAcrossSurfaceFlowPatches(
        residentPatches, fissure, transaction, transferredMassKilogramsOut, transferredEnthalpyJoulesOut,
        donorLedgerForRollback);

    bool addedOrRestoredActiveTile = false;
    bool restoredActiveFromArchive = false;
    std::optional<WorldSurfaceFlowTileKey> firstModifiedTileKey;
    for (const auto& staged : stagedTiles) {
        const auto iterator = store.tiles.find(staged.tileKey);
        if (iterator == store.tiles.end()) {
            continue;
        }
        if (staged.restoredFromArchive && iterator->second.patch.hasActiveMobileFlow) {
            restoredActiveFromArchive = true;
        }
        const bool tileWasModified =
            injected && iterator->second.patch.lastCommittedStateDigest != staged.preInjectionDigest;
        if (!tileWasModified) {
            if (staged.freshlyInserted) {
                store.tiles.erase(iterator);
                store.tileLastKnownCompletedSubsteps.erase(staged.tileKey);
            } else if (staged.reinitializedDryScaffold && !iterator->second.patch.hasActiveMobileFlow) {
                resetPatchToInactive(iterator->second.patch);
            }
            continue;
        }
        iterator->second.lastAccessSequence = ++store.nextAccessSequence;
        if (!firstModifiedTileKey) {
            firstModifiedTileKey = staged.tileKey;
        }
        if ((staged.freshlyInserted || staged.restoredFromArchive) && iterator->second.patch.hasActiveMobileFlow) {
            addedOrRestoredActiveTile = true;
        }
    }
    if (!injected) {
        if (restoredActiveFromArchive) {
            const WorldSurfaceFlowTileKey protectedKey = store.activeTileKey.value_or(WorldSurfaceFlowTileKey{});
            evictAndArchiveOldestTilesAboveLimit(store, true, std::max<std::size_t>(1U, store.maximumCachedActiveTiles),
                                                 protectedKey, fallbackRadiusMeters);
        }
        return false;
    }

    store.coupledStateBufferResident = false;
    if (addedOrRestoredActiveTile || restoredActiveFromArchive) {
        const WorldSurfaceFlowTileKey protectedKey =
            store.activeTileKey.value_or(firstModifiedTileKey.value_or(WorldSurfaceFlowTileKey{}));
        evictAndArchiveOldestTilesAboveLimit(store, true, std::max<std::size_t>(1U, store.maximumCachedActiveTiles),
                                             protectedKey, fallbackRadiusMeters);
    }
    if (auto* activePatch = activePersistentSurfaceFlowTile(store); activePatch != nullptr) {
        const double effectiveRadiusMeters =
            activePatch->planetRadiusMeters > 0.0 ? activePatch->planetRadiusMeters : fallbackRadiusMeters;
        const bool hasWorldTileIdentity =
            activePatch->usesCubeFaceLattice || activePatch->tileKey.sourceRunIdentity != 0U;
        bool neighborhoodHasMobileFlow = activePatch->hasActiveMobileFlow;
        if (!neighborhoodHasMobileFlow && hasWorldTileIdentity && effectiveRadiusMeters > 0.0) {
            for (const auto& neighborKey :
                 collectMooreNeighborhoodTileKeys(activePatch->tileKey, effectiveRadiusMeters)) {
                if (const auto iterator = store.tiles.find(neighborKey);
                    iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
                    neighborhoodHasMobileFlow = true;
                    break;
                }
            }
        }
        if (neighborhoodHasMobileFlow) {
            activePatch->hasActiveNeighborhoodFlow = true;
            if (planetSnapshot != nullptr && hasWorldTileIdentity &&
                activePatch->neighborhoodBaseOverlay.surfaceElevationMeters.empty()) {
                std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
                static_cast<void>(
                    populateNeighborhoodBaseOverlay(*activePatch, *planetSnapshot, columnCache, nullptr, workQueue));
            }
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
