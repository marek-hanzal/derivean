#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Rekeys all hot/archived tiles, seam discharges, seam-flux histories, consumer cursors, and physical apply watermarks
// to nextMatterRevision while preserving monotonic canonical substeps, inter-tile substep lag, and unconsumed outer
// seam-flux obligations across Day-Time advances.
inline void rekeyPersistentSurfaceFlowStoreForDayTimeAdvance(
    PersistentSurfaceFlowStore& store, std::uint64_t nextMatterRevision,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& nextEpochTimestamp,
    const simulation::time::SimulationClock& nextBaseClock, double clockOffsetSeconds) {
    const double safeClockOffsetSeconds =
        (std::isfinite(clockOffsetSeconds) && clockOffsetSeconds > 0.0) ? clockOffsetSeconds : 0.0;
    const simulation::time::SimulationClock rebasedAstronomicalClock =
        simulation::time::advanceSimulationClock(nextBaseClock, safeClockOffsetSeconds);
    const auto rekeyTileKey = [nextMatterRevision](WorldSurfaceFlowTileKey tileKey) noexcept {
        tileKey.sourceMatterRevision = nextMatterRevision;
        return tileKey;
    };
    const auto rekeySeamKey = [&rekeyTileKey](WorldSurfaceFlowSeamKey seamKey) noexcept {
        seamKey.firstTileKey = rekeyTileKey(seamKey.firstTileKey);
        seamKey.secondTileKey = rekeyTileKey(seamKey.secondTileKey);
        return seamKey;
    };

    store.sourceMatterRevision = nextMatterRevision;
    store.hasEpochClock = true;
    store.lastEpochTimestamp = nextEpochTimestamp;
    store.lastEpochTimeMode = simulation::time::TimeMode::DayTime;
    if (store.activeTileKey) {
        store.activeTileKey = rekeyTileKey(*store.activeTileKey);
    }

    store.cachedCoupledDomainLayout = {};
    store.cachedCoupledDomainGraph = {};
    store.coupledStateBufferResident = false;
    store.residentCoupledTilePointers.clear();
    store.residentCoupledTileDigests.clear();
    store.residentCoupledTileSubsteps.clear();
    store.residentCoupledTileElapsedSeconds.clear();

    std::map<WorldSurfaceFlowTileKey, PersistentSurfaceFlowTileEntry> rekeyedTiles;
    for (auto& [oldKey, entry] : store.tiles) {
        const WorldSurfaceFlowTileKey updatedKey = rekeyTileKey(oldKey);
        entry.patch.tileKey = updatedKey;
        entry.patch.sourceMatterRevision = nextMatterRevision;
        entry.patch.lastSimulationClock = rebasedAstronomicalClock;
        entry.patch.neighborhoodGatherTable = {};
        entry.patch.snapshot.reset();
        markCommittedTileStateDigest(entry.patch);
        rekeyedTiles.emplace(updatedKey, std::move(entry));
    }
    store.tiles.swap(rekeyedTiles);

    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> rekeyedArchivedTiles;
    for (auto& [oldKey, archived] : store.archivedTiles) {
        const WorldSurfaceFlowTileKey updatedKey = rekeyTileKey(oldKey);
        archived.tileKey = updatedKey;
        archived.lastSimulationClock = rebasedAstronomicalClock;
        std::map<WorldSurfaceFlowSeamKey, std::uint64_t> rekeyedApplied;
        for (const auto& [oldSeamKey, appliedSubstep] : archived.seamLastPhysicallyAppliedSubsteps) {
            rekeyedApplied.emplace(rekeySeamKey(oldSeamKey), appliedSubstep);
        }
        archived.seamLastPhysicallyAppliedSubsteps.swap(rekeyedApplied);
        rekeyedArchivedTiles.emplace(updatedKey, std::move(archived));
    }
    store.archivedTiles.swap(rekeyedArchivedTiles);

    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> rekeyedDischarges;
    for (auto& [oldSeamKey, discharges] : store.seamEdgeDischargesSquareMetersPerSecond) {
        rekeyedDischarges.emplace(rekeySeamKey(oldSeamKey), std::move(discharges));
    }
    store.seamEdgeDischargesSquareMetersPerSecond.swap(rekeyedDischarges);

    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> rekeyedHistories;
    for (auto& [oldSeamKey, history] : store.seamFluxHistories) {
        history.setSessionIdentity(store.sourceRunIdentity, nextMatterRevision);
        rekeyedHistories.emplace(rekeySeamKey(oldSeamKey), std::move(history));
    }
    store.seamFluxHistories.swap(rekeyedHistories);

    std::map<std::pair<WorldSurfaceFlowTileKey, WorldSurfaceFlowSeamKey>, simulation::history::HistoryConsumerCursor>
        rekeyedCursors;
    for (const auto& [oldPair, cursor] : store.seamConsumerCursors) {
        rekeyedCursors.emplace(std::make_pair(rekeyTileKey(oldPair.first), rekeySeamKey(oldPair.second)), cursor);
    }
    store.seamConsumerCursors.swap(rekeyedCursors);

    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t> rekeyedPhysicalWatermarks;
    for (const auto& [oldApplicationKey, appliedSubstep] : store.seamLastPhysicallyAppliedSubsteps) {
        SurfaceFlowSeamApplicationKey updatedApplicationKey = oldApplicationKey;
        updatedApplicationKey.sourceMatterRevision = nextMatterRevision;
        updatedApplicationKey.receiverTileKey = rekeyTileKey(oldApplicationKey.receiverTileKey);
        updatedApplicationKey.seamKey = rekeySeamKey(oldApplicationKey.seamKey);
        rekeyedPhysicalWatermarks.emplace(updatedApplicationKey, appliedSubstep);
    }
    store.seamLastPhysicallyAppliedSubsteps.swap(rekeyedPhysicalWatermarks);

    std::set<WorldSurfaceFlowSeamKey> rekeyedDeferredOuterSeams;
    for (const auto& oldSeamKey : store.deferredOuterSeamKeys) {
        rekeyedDeferredOuterSeams.emplace(rekeySeamKey(oldSeamKey));
    }
    store.deferredOuterSeamKeys.swap(rekeyedDeferredOuterSeams);

    std::map<WorldSurfaceFlowSeamKey, std::uint64_t> rekeyedFirstMandatory;
    for (const auto& [oldSeamKey, firstSubstep] : store.seamFirstMandatorySubsteps) {
        rekeyedFirstMandatory.emplace(rekeySeamKey(oldSeamKey), firstSubstep);
    }
    store.seamFirstMandatorySubsteps.swap(rekeyedFirstMandatory);

    std::map<WorldSurfaceFlowSeamKey, std::uint8_t> rekeyedReceiverMasks;
    for (const auto& [oldSeamKey, mask] : store.seamPendingReceiverMasks) {
        rekeyedReceiverMasks.emplace(rekeySeamKey(oldSeamKey), mask);
    }
    store.seamPendingReceiverMasks.swap(rekeyedReceiverMasks);

    std::map<WorldSurfaceFlowTileKey, std::uint64_t> rekeyedLastKnownSubsteps;
    for (const auto& [oldTileKey, completedSubstep] : store.tileLastKnownCompletedSubsteps) {
        rekeyedLastKnownSubsteps.emplace(rekeyTileKey(oldTileKey), completedSubstep);
    }
    store.tileLastKnownCompletedSubsteps.swap(rekeyedLastKnownSubsteps);
}

} // namespace derivean::engine::surfaceFlowPatch
