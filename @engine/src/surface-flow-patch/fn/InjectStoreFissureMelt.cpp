#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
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
    std::vector<WorldSurfaceFlowTileKey> freshlyInsertedKeys;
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
            auto iterator = store.tiles.find(tileKey);
            const bool insertedNewEntry = iterator == store.tiles.end();
            if (insertedNewEntry) {
                iterator = store.tiles.emplace(tileKey, PersistentSurfaceFlowTileEntry{}).first;
                freshlyInsertedKeys.push_back(tileKey);
            }
            auto& patch = iterator->second.patch;
            if (!isValidMeltReceivableSurfaceFlowPatch(&patch)) {
                patch.tileKey = tileKey;
                patch.enableAstronomicalForcing = store.enableAstronomicalForcing;
                const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters);
                const bool isActiveTile = store.activeTileKey && *store.activeTileKey == tileKey;
                initializeLocalSurfaceFlowPatch(patch, *planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                                isActiveTile, nullptr, workQueue, false, true);
                patch.tileKey = tileKey;
                patch.sourceRunIdentity = store.sourceRunIdentity;
                patch.sourceMatterRevision = store.sourceMatterRevision;
                patch.completedCanonicalSubsteps = store.completedCanonicalSubsteps;
                patch.localElapsedSeconds = store.sessionElapsedSeconds;
                patch.lastSimulationClock = rebasedClock;
                iterator->second.lastAccessSequence = ++store.nextAccessSequence;
                store.tileLastKnownCompletedSubsteps[tileKey] = store.completedCanonicalSubsteps;
            }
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
    if (!injected) {
        for (const WorldSurfaceFlowTileKey& insertedKey : freshlyInsertedKeys) {
            if (const auto iterator = store.tiles.find(insertedKey);
                iterator != store.tiles.end() && !iterator->second.patch.hasActiveMobileFlow) {
                store.tiles.erase(iterator);
                store.tileLastKnownCompletedSubsteps.erase(insertedKey);
            }
        }
        return false;
    }

    store.coupledStateBufferResident = false;
    if (auto* activePatch = activePersistentSurfaceFlowTile(store); activePatch != nullptr) {
        bool neighborhoodHasMobileFlow = activePatch->hasActiveMobileFlow;
        if (!neighborhoodHasMobileFlow && activePatch->usesCubeFaceLattice && activePatch->planetRadiusMeters > 0.0) {
            for (const auto& neighborKey :
                 collectMooreNeighborhoodTileKeys(activePatch->tileKey, activePatch->planetRadiusMeters)) {
                if (const auto iterator = store.tiles.find(neighborKey);
                    iterator != store.tiles.end() && iterator->second.patch.hasActiveMobileFlow) {
                    neighborhoodHasMobileFlow = true;
                    break;
                }
            }
        }
        if (neighborhoodHasMobileFlow) {
            activePatch->hasActiveNeighborhoodFlow = true;
            if (planetSnapshot != nullptr && activePatch->usesCubeFaceLattice &&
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
